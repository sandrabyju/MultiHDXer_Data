#!/usr/bin/env python
"""
Split the frames of each populated OC/IC bin into 3 sets for uncertainty
estimation of the 3-ensemble (Na/apo/Ca) grid-binned reweighting.

Uses the existing bin grid (grid_nbins50/bin_info.npz from bin_calc_hdx.py,
whose frame_bin_assignment plays the role of model_to_grid.dat). Bins with
fewer than MIN_FRAMES frames are dropped. In every kept bin the frames are
taken in file order and dealt in turn: 1st -> set 1, 2nd -> set 2,
3rd -> set 3, 4th -> set 1, ... so each set gets a third of every bin (sizes
differ by at most 1) and the same mix of simulation sources. The combined
frame order is four concatenated blocks (3Na, 2Na, apo, Ca), so contiguous thirds would make the sets
differ systematically -- do not split that way.

Each set is a binned ensemble on the same kept bins:
  * Contacts / Hbonds per residue = mean over that set's frames in the bin
  * eqpop_bin_weights_3ens.dat = that set's bin counts, rescaled so each of the
    3 states holds a third (same rule as gen_equal_pop_bin_weights.py)
set0 holds all frames of the kept bins (central value for the bar plot).

Outputs in OUT_DIR:
  set0/ set1/ set2/ set3/  Contacts_/Hbonds_chain_0_res_*.tmp, Intrinsic_rates.dat,
                           eqpop_bin_weights_3ens.dat, bin_weights.dat,
                           bin_info.npz, bin_definition.dat
  frame_to_set.dat         set of each frame (1-3; 0 = dropped bin)

Config via environment: CONTACTS_DIR (per-frame Contacts/Hbonds and Intrinsic_rates.dat),
BIN_INFO, OUT_DIR, MIN_FRAMES (6), LOW (9), HIGH (15)
"""
import os
import re
import glob
import shutil
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
BIN_INFO = os.environ.get("BIN_INFO", f"{HERE}/grid_nbins50/bin_info.npz")
SRC_DIR = os.environ["CONTACTS_DIR"]
OUT_DIR = os.environ.get("OUT_DIR", f"{HERE}/split3")
MIN_FRAMES = int(os.environ.get("MIN_FRAMES", "6"))
LOW = float(os.environ.get("LOW", "9"))
HIGH = float(os.environ.get("HIGH", "15"))
NSETS = 3

PREFIXES = ["Contacts_chain_0_res_", "Hbonds_chain_0_res_"]
STATE_NAMES = ["open", "semi-occluded", "occluded"]
# Blocks of the combined frame order, for the set-composition check
SOURCES = [("3na", 34463), ("2na", 12390), ("apo", 12211), ("ca", 29532)]


def res_files(prefix):
    fs = [f for f in glob.glob(os.path.join(SRC_DIR, prefix + "*.tmp"))
          if not os.path.basename(f).startswith("._")]
    return sorted(fs, key=lambda f: int(re.search(r"res_(\d+)\.tmp$", f).group(1)))


def eq_pop(counts, state_of_bin):
    """Bin counts rescaled so each state holds 1/3; weights sum to len(counts)."""
    w = np.empty_like(counts)
    for k in range(len(STATE_NAMES)):
        state = state_of_bin == k
        w[state] = counts[state] / counts[state].sum() / len(STATE_NAMES)
    return w * len(counts)


info = np.load(BIN_INFO, allow_pickle=True)
nbins = int(info["nbins"])
nframes = int(info["nframes"])
sorted_bins = np.asarray(info["sorted_bins"])
bin_weights = np.asarray(info["bin_weights"], dtype=float)
oc_centers = np.asarray(info["oc_centers"])
ic_centers = np.asarray(info["ic_centers"])
bin_of_frame = np.asarray(info["frame_bin_assignment"])
if len(bin_of_frame) != nframes:
    raise SystemExit(f"frame_bin_assignment has {len(bin_of_frame)} entries, expected {nframes}")
if (np.bincount(np.searchsorted(sorted_bins, bin_of_frame), minlength=len(sorted_bins))
        != bin_weights).any():
    raise SystemExit("frame_bin_assignment does not match bin_weights")

keep = bin_weights >= MIN_FRAMES
kept = sorted_bins[keep]                          # linear bin ids that are kept
nkept = len(kept)
oc_of_bin = oc_centers[kept // nbins]
state_of_bin = np.where(oc_of_bin < LOW, 0, np.where(oc_of_bin > HIGH, 2, 1))
for k, name in enumerate(STATE_NAMES):
    if not (state_of_bin == k).any():
        raise SystemExit(f"no bins left in state '{name}' after the >= {MIN_FRAMES} frame "
                         f"filter; its 1/3 of the initial weight cannot be assigned")

# Bin index of each frame within the kept bins; -1 for frames of dropped bins
bin_cell = np.full(nframes, -1)
in_kept = np.isin(bin_of_frame, kept)
bin_cell[in_kept] = np.searchsorted(kept, bin_of_frame[in_kept])

# Deal the frames of each kept bin in turn (file order, no random numbers)
frame_set = np.zeros(nframes, dtype=int)
for cell in range(nkept):
    idx = np.flatnonzero(bin_cell == cell)        # file order
    frame_set[idx] = np.arange(len(idx)) % NSETS + 1

print(f"{nframes} frames, {len(sorted_bins)} bins; kept {nkept} bins with >= {MIN_FRAMES} frames "
      f"({int(bin_weights[keep].sum())} frames), dropped {len(sorted_bins) - nkept} bins "
      f"({nframes - int(bin_weights[keep].sum())} frames)")

selections = {0: frame_set > 0}
selections.update({s: frame_set == s for s in range(1, NSETS + 1)})
counts = {s: np.bincount(bin_cell[sel], minlength=nkept).astype(float)
          for s, sel in selections.items()}

src_of_frame = np.concatenate([np.full(n, i) for i, (_, n) in enumerate(SOURCES)])
for s, sel in selections.items():
    per_state = " ".join(f"{name} {int(counts[s][state_of_bin == k].sum())}"
                         for k, name in enumerate(STATE_NAMES))
    mix = " ".join(f"{name} {100 * (src_of_frame[sel] == i).mean():.0f}%"
                   for i, (name, _) in enumerate(SOURCES))
    print(f"  set{s}: {int(counts[s].sum())} frames, {per_state}, "
          f"min per bin {int(counts[s].min())} | sources: {mix}")
    os.makedirs(os.path.join(OUT_DIR, f"set{s}"), exist_ok=True)

# The count-weighted average of the 3 sets' bin means must equal the full bin mean
check_file = res_files(PREFIXES[0])[0]
check_vals = np.loadtxt(check_file)[:nframes]
means = {s: np.bincount(bin_cell[sel], weights=check_vals[sel], minlength=nkept) / counts[s]
         for s, sel in selections.items()}
recombined = sum(counts[s] * means[s] for s in range(1, NSETS + 1)) / counts[0]
if not np.allclose(recombined, means[0]):
    raise SystemExit("recombining the 3 sets' bin means does not reproduce the full bin mean")
print(f"  check: recombined bin means match set0 on {os.path.basename(check_file)}")

for prefix in PREFIXES:
    files = res_files(prefix)
    if not files:
        raise SystemExit(f"no {prefix}*.tmp in {SRC_DIR}")
    for f in files:
        vals = np.loadtxt(f)
        if vals.shape[0] < nframes:
            raise SystemExit(f"{os.path.basename(f)} has {vals.shape[0]} rows, expected {nframes}")
        vals = vals[:nframes]                     # res_304 is written one frame long
        for s, sel in selections.items():
            mean = np.bincount(bin_cell[sel], weights=vals[sel], minlength=nkept) / counts[s]
            np.savetxt(os.path.join(OUT_DIR, f"set{s}", os.path.basename(f)), mean, fmt="%.8f")
    print(f"  wrote {len(files)} {prefix}*.tmp per set")

rates = os.path.join(SRC_DIR, "Intrinsic_rates.dat")
for s in selections:
    d = os.path.join(OUT_DIR, f"set{s}")
    shutil.copy2(rates, d)
    w = eq_pop(counts[s], state_of_bin)
    for k, name in enumerate(STATE_NAMES):
        frac = w[state_of_bin == k].sum() / w.sum()
        if not np.isclose(frac, 1 / len(STATE_NAMES)):
            raise SystemExit(f"set{s} initial weights give {frac:.4f} to '{name}', expected 1/3")
    np.savetxt(os.path.join(d, "eqpop_bin_weights_3ens.dat"), w, fmt="%.10f")
    np.savetxt(os.path.join(d, "bin_weights.dat"), counts[s], fmt="%.6f")
    np.savez(os.path.join(d, "bin_info.npz"),
             oc_edges=info["oc_edges"], ic_edges=info["ic_edges"],
             oc_centers=oc_centers, ic_centers=ic_centers,
             nbins=nbins, nframes=int(counts[s].sum()),
             n_populated=nkept,
             sorted_bins=kept,
             bin_weights=counts[s],
             frame_bin_assignment=bin_of_frame[selections[s]])
    pd.DataFrame({
        "bin": np.arange(nkept),
        "linear_bin": kept,
        "oc_center": oc_of_bin,
        "ic_center": ic_centers[kept % nbins],
        "state": [STATE_NAMES[k] for k in state_of_bin],
        "population": counts[s].astype(int),
        "init_weight": np.round(w, 6),
    }).to_csv(os.path.join(d, "bin_definition.dat"), sep="\t", index=False)

np.savetxt(os.path.join(OUT_DIR, "frame_to_set.dat"), frame_set, fmt="%d")
print(f"wrote {OUT_DIR}/set0..set{NSETS} (each state holds 1/3 of the initial weights), "
      f"frame_to_set.dat")
