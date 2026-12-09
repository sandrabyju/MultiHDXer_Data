#!/usr/bin/env python3
"""
Split the models of each grid cell into 3 sets for uncertainty estimation.

Uses the existing grid (grid_bw0p5: grid_definition.dat,
model_to_grid.dat). Cells with fewer than MIN_MODELS models are dropped.
In every kept cell the models are taken in file order and dealt in turn:
1st -> set 1, 2nd -> set 2, 3rd -> set 3, 4th -> set 1, ... so each set gets
a third of every cell (sizes differ by at most 1) and a mix of the MSA
fractions (the file order is f40, f50, f60).

Each set is a grid ensemble on the same kept cells:
  * Contacts / Hbonds per residue = mean over that set's models in the cell
  * grid_initial_weights_eqOFIF.dat = that set's cell counts, rescaled so OF
    and IF each hold half (same rule as make_eq_OF_IF_weights.py)
set0 holds all models of the kept cells (central value for the bar plot).

Outputs in OUT_DIR:
  set0/ set1/ set2/ set3/  Contacts_/Hbonds_chain_0_res_*.tmp, f40_Intrinsic_rates.dat,
                           grid_initial_weights_eqOFIF.dat, grid_definition.dat
  model_to_set.dat         set of each model (1-3; 0 = dropped cell)

Config via environment: GRID_DIR, CONTACTS_DIR, OUT_DIR, MIN_MODELS (6)
"""
import os
import re
import glob
import shutil
import numpy as np
import pandas as pd

GRID_DIR = os.environ.get("GRID_DIR", "grid_bw0p5")
SRC_DIR = os.path.join(os.environ.get("CONTACTS_DIR", "calc_hdx_combined"), "af")
OUT_DIR = os.environ.get("OUT_DIR", "split3")
MIN_MODELS = int(os.environ.get("MIN_MODELS", "6"))
NSETS = 3

PREFIXES = ["Contacts_chain_0_res_", "Hbonds_chain_0_res_"]


def res_files(prefix):
    fs = [f for f in glob.glob(os.path.join(SRC_DIR, prefix + "*.tmp"))
          if not os.path.basename(f).startswith("._")]
    return sorted(fs, key=lambda f: int(re.search(r"res_(\d+)\.tmp$", f).group(1)))


def eq_of_if(counts, is_of):
    w = np.empty_like(counts)
    for state in (is_of, ~is_of):
        w[state] = 0.5 * counts[state] / counts[state].sum()
    return w * len(counts)


g = pd.read_csv(os.path.join(GRID_DIR, "grid_definition.dat"), sep=r"\s+")
grid_of_model = np.loadtxt(os.path.join(GRID_DIR, "model_to_grid.dat")).astype(int)
nframes = len(grid_of_model)
if (np.bincount(grid_of_model, minlength=len(g)) != g["population"].to_numpy()).any():
    raise SystemExit("model_to_grid.dat does not match grid_definition.dat populations")

keep = g["population"].to_numpy() >= MIN_MODELS
kept = np.flatnonzero(keep)                       # old grid indices that are kept
new_index = np.full(len(g), -1)
new_index[kept] = np.arange(len(kept))
is_of = (g["intra_center"] > g["extra_center"]).to_numpy()[kept]

model_set = np.zeros(nframes, dtype=int)
for old in kept:
    idx = np.flatnonzero(grid_of_model == old)    # file order
    model_set[idx] = np.arange(len(idx)) % NSETS + 1

model_cell = new_index[grid_of_model]             # -1 for dropped cells
nkept = len(kept)
print(f"{nframes} models, {len(g)} cells; kept {nkept} cells with >= {MIN_MODELS} models "
      f"({int(keep.dot(g['population']))} models), dropped {len(g) - nkept} cells "
      f"({nframes - int(keep.dot(g['population']))} models)")

selections = {0: model_set > 0}
selections.update({s: model_set == s for s in range(1, NSETS + 1)})
counts = {s: np.bincount(model_cell[sel], minlength=nkept).astype(float)
          for s, sel in selections.items()}
for s in selections:
    print(f"  set{s}: {int(counts[s].sum())} models, OF {int(counts[s][is_of].sum())}, "
          f"IF {int(counts[s][~is_of].sum())}, min per cell {int(counts[s].min())}")
    os.makedirs(os.path.join(OUT_DIR, f"set{s}"), exist_ok=True)

for prefix in PREFIXES:
    files = res_files(prefix)
    if not files:
        raise SystemExit(f"no {prefix}*.tmp in {SRC_DIR}")
    for f in files:
        vals = np.loadtxt(f)
        if vals.shape[0] != nframes:
            raise SystemExit(f"{os.path.basename(f)} has {vals.shape[0]} rows, expected {nframes}")
        for s, sel in selections.items():
            mean = np.bincount(model_cell[sel], weights=vals[sel], minlength=nkept) / counts[s]
            np.savetxt(os.path.join(OUT_DIR, f"set{s}", os.path.basename(f)), mean, fmt="%.6f")
    print(f"  wrote {len(files)} {prefix}*.tmp per set")

rates = glob.glob(os.path.join(GRID_DIR, "*_Intrinsic_rates.dat"))[0]
for s in selections:
    d = os.path.join(OUT_DIR, f"set{s}")
    shutil.copy(rates, d)
    w = eq_of_if(counts[s], is_of)
    np.savetxt(os.path.join(d, "grid_initial_weights_eqOFIF.dat"), w, fmt="%.10f")
    pd.DataFrame({
        "grid": np.arange(nkept),
        "old_grid": kept,
        "intra_center": g["intra_center"].to_numpy()[kept],
        "extra_center": g["extra_center"].to_numpy()[kept],
        "population": counts[s].astype(int),
        "init_weight": np.round(w, 6),
    }).to_csv(os.path.join(d, "grid_definition.dat"), sep="\t", index=False)

np.savetxt(os.path.join(OUT_DIR, "model_to_set.dat"), model_set, fmt="%d")
print(f"wrote {OUT_DIR}/set0..set{NSETS} (OF and IF each half of the initial weights), model_to_set.dat")
