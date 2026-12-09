#!/usr/bin/env python3
"""
Build a GRID-averaged calc_hdx ensemble for reweighting on CV grid cells
instead of individual models (same scheme as HDX_LeuT/grid_ensemble).

Each model has (intra, extra) contacts from contacts_prod.csv. The plane is cut
into square cells of width GRID_BW; every occupied cell becomes one "frame":
  * Contacts / Hbonds per residue = mean over the models in the cell
  * initial weight = cell population, scaled so the weights sum to N_grid

contacts_prod.csv and calc_hdx_combined/af must list models in the same order
(f40, f50, f60); row counts are checked.

Outputs in OUT_DIR:
  Contacts_/Hbonds_chain_0_res_*.tmp, f40_Intrinsic_rates.dat,
  grid_initial_weights.dat, grid_definition.dat

Config via environment: GRID_BW (0.5), CV_FILE, RMSD_FILE, CONTACTS_DIR, OUT_DIR, RATES
"""
import os
import re
import glob
import shutil
import numpy as np
import pandas as pd

GRID_BW = float(os.environ.get("GRID_BW", "0.5"))
CV_FILE = os.environ.get("CV_FILE", "contacts_prod.csv")
RMSD_FILE = os.environ.get("RMSD_FILE", "rmsd_prod_all.csv")
SRC_DIR = os.path.join(os.environ.get("CONTACTS_DIR", "calc_hdx_combined"), "af")
OUT_DIR = os.environ.get("OUT_DIR", "grid_bw0p5")
RATES = os.environ.get("RATES", os.path.join(SRC_DIR, "f40_Intrinsic_rates.dat"))
IF_RMSD = 3.0

PREFIXES = ["Contacts_chain_0_res_", "Hbonds_chain_0_res_"]


def res_files(prefix):
    fs = [f for f in glob.glob(os.path.join(SRC_DIR, prefix + "*.tmp"))
          if not os.path.basename(f).startswith("._")]
    return sorted(fs, key=lambda f: int(re.search(r"res_(\d+)\.tmp$", f).group(1)))


cv = pd.read_csv(CV_FILE)
intra, extra = cv["intra"].to_numpy(), cv["extra"].to_numpy()
nframes = len(cv)
rmsd = pd.read_csv(RMSD_FILE)["rmsd"].to_numpy()
if len(rmsd) != nframes:
    raise SystemExit(f"{RMSD_FILE} has {len(rmsd)} rows, {CV_FILE} has {nframes}")
print(f"{nframes} models, grid width {GRID_BW}")

xedges = np.arange(np.floor(intra.min()), np.ceil(intra.max()) + GRID_BW, GRID_BW)
yedges = np.arange(np.floor(extra.min()), np.ceil(extra.max()) + GRID_BW, GRID_BW)
nx, ny = len(xedges) - 1, len(yedges) - 1
ix = np.clip(np.digitize(intra, xedges) - 1, 0, nx - 1)
iy = np.clip(np.digitize(extra, yedges) - 1, 0, ny - 1)
cell = ix * ny + iy

occ, sf = np.unique(cell, return_inverse=True)   # sf = grid index of each model
ngrid = len(occ)
counts = np.bincount(sf, minlength=ngrid).astype(float)
print(f"grid: {nx} x {ny} cells, {ngrid} occupied")

os.makedirs(OUT_DIR, exist_ok=True)
for prefix in PREFIXES:
    files = res_files(prefix)
    if not files:
        raise SystemExit(f"no {prefix}*.tmp in {SRC_DIR}")
    for f in files:
        vals = np.loadtxt(f)
        if vals.shape[0] != nframes:
            raise SystemExit(f"{os.path.basename(f)} has {vals.shape[0]} rows, expected {nframes}")
        mean = np.bincount(sf, weights=vals, minlength=ngrid) / counts
        np.savetxt(os.path.join(OUT_DIR, os.path.basename(f)), mean, fmt="%.6f")
    print(f"  wrote {len(files)} {prefix}*.tmp")

shutil.copy(RATES, OUT_DIR)

w = counts / counts.sum() * ngrid
np.savetxt(os.path.join(OUT_DIR, "grid_initial_weights.dat"), w, fmt="%.10f")

xc = 0.5 * (xedges[:-1] + xedges[1:])
yc = 0.5 * (yedges[:-1] + yedges[1:])
n_if = np.bincount(sf, weights=(rmsd > IF_RMSD).astype(float), minlength=ngrid)
pd.DataFrame({
    "grid": np.arange(ngrid),
    "intra_center": np.round(xc[occ // ny], 3),
    "extra_center": np.round(yc[occ % ny], 3),
    "population": counts.astype(int),
    "init_weight": np.round(w, 6),
    "n_IF": n_if.astype(int),
}).to_csv(os.path.join(OUT_DIR, "grid_definition.dat"), sep="\t", index=False)

np.savetxt(os.path.join(OUT_DIR, "model_to_grid.dat"), sf, fmt="%d")
print(f"  wrote grid_initial_weights.dat (sum {w.sum():.4f} = N_grid {ngrid}),"
      f" grid_definition.dat, model_to_grid.dat")
