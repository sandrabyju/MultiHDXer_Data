#!/usr/bin/env python3
"""
Compute NCX-style coordination-number CVs over ALL LeuT trajectories for both
systems (WT and Y268A, every DCD run), using ONLY the switching pairs
identified in contact_switch.csv, with the PSF as topology.

The CSV (from the contact-switch script) has columns:
    side, set, i, j, d_of, d_if, d_contact, d_broken, delta, is_switch
We keep rows with is_switch == True, and for each such (i, j) pair add the
rational switching function of its Ca-Ca distance to that side's CV:

        s(r) = [1 - (r/r0)^n] / [1 - (r/r0)^m]      (paper: n=4, m=8)

  intra_CV = sum of s(r) over intra switching pairs
  extra_CV = sum of s(r) over extra switching pairs

NOTE: this is a PAIR-restricted CV (only pairs that pass the switch test),
which differs from the NCX group-vs-group sum over all region pairs. Sharper
and more state-discriminating, but a departure from the strict NCX formalism.

Ca atom indices are resolved PER SYSTEM from that system's PSF (the WT and
Y268A topologies have different atom counts). Output is one combined table
tagged by (system, run).

Requires: MDAnalysis, numpy, pandas

Crystal reference (r0=7 A): OF/3TT1 ~ (intra 19, extra 1.5),
IF/3TT3 ~ (intra 3, extra 9.2).
"""

import os
import numpy as np
import pandas as pd
import MDAnalysis as mda

# ---------------------------------------------------------------- config
BASE = os.environ["TRAJ_DIR"]   # folder with the PSF/DCD files

CSV  = "contact_switch.csv"

# (system, psf topology, [dcd runs]) -- run over every trajectory
SYSTEMS = [
    ("WT", os.path.join(BASE, "LeuT_WT_protonly.psf"),
     [os.path.join(BASE, "LeuT_WT_protonly_run1.dcd"),
      os.path.join(BASE, "LeuT_WT_protonly_run2.dcd"),
      os.path.join(BASE, "LeuT_WT_protonly_run3.dcd")]),
    ("Y268A", os.path.join(BASE, "LeuT_Y268A_protonly.psf"),
     [os.path.join(BASE, "LeuT_Y268A_protonly_run1.dcd"),
      os.path.join(BASE, "LeuT_Y268A_protonly_run2.dcd"),
      os.path.join(BASE, "LeuT_Y268A_protonly_run3.dcd")]),
]

R0 = 7.0      # Angstrom (calibrated against the crystal test)
NN = 4        # paper
MM = 8        # paper (= 2*NN)

STRIDE = 1

OUT = "cv_timeseries.dat"
# ----------------------------------------------------------------


def switch(r, r0=R0, n=NN, m=MM):
    x = np.asarray(r, dtype=np.float64) / r0
    num = 1.0 - x ** n
    den = 1.0 - x ** m
    out = np.empty_like(x)
    near = np.abs(x - 1.0) < 1e-6
    out[near] = float(n) / float(m)
    ok = ~near
    out[ok] = num[ok] / den[ok]
    return out


# ---------------------------------------------------------------- load switching pairs
print("Loading switching pairs")
print("-" * 70)
cdf = pd.read_csv(CSV)
sw = cdf[cdf["is_switch"] == True].copy()   # noqa: E712  (also handles "True" strings below)
if sw.empty:
    sw = cdf[cdf["is_switch"].astype(str).str.lower() == "true"].copy()
if sw.empty:
    raise SystemExit(f"No switching pairs (is_switch True) found in {CSV}")

intra_pairs_all = list(zip(sw.loc[sw.side == "intra", "i"].astype(int),
                           sw.loc[sw.side == "intra", "j"].astype(int)))
extra_pairs_all = list(zip(sw.loc[sw.side == "extra", "i"].astype(int),
                           sw.loc[sw.side == "extra", "j"].astype(int)))
needed = sorted({r for pair in (intra_pairs_all + extra_pairs_all) for r in pair})
print(f"  {CSV}: {len(sw)} switching pairs "
      f"({len(intra_pairs_all)} intra, {len(extra_pairs_all)} extra)")


# ---------------------------------------------------------------- helpers
def build_ca_index(universe, resids):
    """resid -> CA atom index for this topology (indices differ per system)."""
    ca_idx, missing = {}, []
    for r in resids:
        g = universe.select_atoms(f"name CA and resid {r}")
        if g.n_atoms == 0:
            missing.append(r)
        else:
            ca_idx[r] = g.atoms[0].index
    return ca_idx, missing


def valid(pairs, ca_idx):
    return [(i, j) for (i, j) in pairs if i in ca_idx and j in ca_idx]


def idx_arrays(pairs, ca_idx):
    if not pairs:
        return np.array([], int), np.array([], int)
    A = np.array([ca_idx[i] for i, j in pairs], int)
    B = np.array([ca_idx[j] for i, j in pairs], int)
    return A, B


# ---------------------------------------------------------------- loop systems / runs
all_rows = []
for system, psf, dcds in SYSTEMS:
    print("\n" + "=" * 70)
    print(f"SYSTEM {system}")
    print("=" * 70)
    print(f"  topology: {psf}")

    # Ca indices from the topology (same for every run of this system)
    u_top = mda.Universe(psf)
    ca_idx, missing = build_ca_index(u_top, needed)
    if missing:
        print(f"  !! missing CA for resids {missing} -- pairs using them are dropped")
    intra_pairs = valid(intra_pairs_all, ca_idx)
    extra_pairs = valid(extra_pairs_all, ca_idx)
    iA, iB = idx_arrays(intra_pairs, ca_idx)
    eA, eB = idx_arrays(extra_pairs, ca_idx)
    print(f"  usable pairs: {len(intra_pairs)} intra, {len(extra_pairs)} extra")

    for dcd in dcds:
        run = os.path.splitext(os.path.basename(dcd))[0].split("_")[-1]  # runN
        if not os.path.isfile(dcd):
            print(f"  !! missing trajectory {dcd} -- skipped")
            continue
        u = mda.Universe(psf, dcd)
        nfr = len(u.trajectory)
        print(f"  {run}: {nfr} frames  ({os.path.basename(dcd)})")
        for ts in u.trajectory[::STRIDE]:
            pos = ts.positions
            intra_cv = switch(np.linalg.norm(pos[iA] - pos[iB], axis=1)).sum() if iA.size else 0.0
            extra_cv = switch(np.linalg.norm(pos[eA] - pos[eB], axis=1)).sum() if eA.size else 0.0
            all_rows.append({"system": system, "run": run,
                             "frame": ts.frame, "time_ps": ts.time,
                             "intra_CV": intra_cv, "extra_CV": extra_cv})

if not all_rows:
    raise SystemExit("No frames processed -- check PSF/DCD paths.")

df = pd.DataFrame(all_rows)[["system", "run", "frame", "time_ps", "intra_CV", "extra_CV"]]
df.to_csv(OUT, sep="\t", index=False, float_format="%.5f")
print(f"\nWrote {OUT}  ({len(df)} frames total)")

# ---------------------------------------------------------------- summary
print("\n" + "-" * 70)
print("CV RANGES per system (for the 2D grid limits)")
print("-" * 70)
for system, g in df.groupby("system"):
    for c in ["intra_CV", "extra_CV"]:
        print(f"  {system:6} {c:10} min={g[c].min():8.3f}  max={g[c].max():8.3f}  "
              f"mean={g[c].mean():8.3f}")
print("\n  Crystal reference (r0=7): OF~(19,1.5)  IF~(3,9.2).")
