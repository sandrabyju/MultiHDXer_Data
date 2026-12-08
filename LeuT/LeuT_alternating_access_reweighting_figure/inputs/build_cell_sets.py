#!/usr/bin/env python3
"""Build bw=0.2 grid ensembles: set0 = kept cells, sets 1-3 = in-cell frame stride.

Same CV binning as grid_ensemble/setup_grid_ensemble.py (GRID_BW=0.2). Occupied
cells with fewer than MIN_POP frames are dropped. The remaining cells (same list
and order in every set) are the super-frames:

  set0 : mean Contacts/Hbonds over ALL frames in the cell
  setk : frames of that cell, in concatenated order ("as they come"), go to
         set (j % 3) + 1, then mean over that set's members

Initial weights keep the relative populations inside OF and inside IF, then
rescale the two groups so each has total weight N_kept/2 (equal OF/IF prior;
sum of all weights == N_kept, HDXer convention). Requires numpy + pandas.

Config: CONTACTS_DIR (required), OUT_BASE, FORCE=1 to overwrite, MIN_POP (default 6),
GRID_BW (default 0.2).
"""
import glob
import os
import re
import shutil
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
GRID_BW = float(os.environ.get("GRID_BW", "0.2"))
MIN_POP = int(os.environ.get("MIN_POP", "6"))
CV_FILE = os.path.join(HERE, "cv_timeseries.dat")
SRC_DIR = os.environ["CONTACTS_DIR"]   # per-frame Contacts/Hbonds .tmp files and intrinsic rates
OUT_BASE = os.environ.get("OUT_BASE", os.path.join(HERE, "grid_bw0p2_min%d" % MIN_POP))
FORCE = os.environ.get("FORCE", "0") == "1"
PREFIXES = ["Contacts_chain_0_res_", "Hbonds_chain_0_res_"]
NSTRIDE = 3
SETS = ["set0"] + ["set%d" % k for k in range(1, NSTRIDE + 1)]


def res_files(prefix):
    fs = [f for f in glob.glob(os.path.join(SRC_DIR, prefix + "*.tmp"))
          if not os.path.basename(f).startswith("._")]

    def resid(f):
        return int(re.search(r"res_(\d+)\.tmp$", os.path.basename(f)).group(1))

    return sorted(fs, key=resid)


def equal_of_if_weights(counts, is_of):
    """Relative pops within each state, then OF and IF each sum to ngrid/2."""
    w = np.asarray(counts, dtype=float).copy()
    ngrid = w.size
    for mask in (is_of, ~is_of):
        s = w[mask].sum()
        if s <= 0:
            raise SystemExit("cannot balance OF/IF: one state has total count 0")
        w[mask] *= (0.5 * ngrid) / s
    return w


def write_grid(out_dir, means_by_file, counts, xc, yc, ny, occ, sys_arr, members):
    os.makedirs(out_dir, exist_ok=True)
    ngrid = len(occ)
    for fname, mean in means_by_file.items():
        np.savetxt(os.path.join(out_dir, fname), mean, fmt="%.6f")
    doms, fracs = [], []
    for idx in members:
        vc = pd.Series(sys_arr[idx]).value_counts()
        doms.append(vc.idxmax())
        fracs.append(vc.max() / vc.sum())
    is_of = np.array(doms) == "WT"
    w = equal_of_if_weights(counts, is_of)
    np.savetxt(os.path.join(out_dir, "grid_initial_weights.dat"), w, fmt="%.10f")
    rows = []
    for g, cid in enumerate(occ):
        cx, cy = int(cid) // ny, int(cid) % ny
        rows.append((g, int(cid), round(float(xc[cx]), 3), round(float(yc[cy]), 3),
                     int(counts[g]), round(float(w[g]), 6), doms[g], round(float(fracs[g]), 3)))
    pd.DataFrame(rows, columns=["grid", "cell_id", "intra_center", "extra_center",
                                "population", "init_weight", "dom_system", "dom_frac"]
                 ).to_csv(os.path.join(out_dir, "grid_definition.dat"), sep="\t", index=False)
    for r in glob.glob(os.path.join(SRC_DIR, "*Intrinsic_rates.dat")):
        if not os.path.basename(r).startswith("._"):
            shutil.copy(r, out_dir)
    return w


def main():
    cv = pd.read_csv(CV_FILE, sep=r"\s+")
    intra = cv["intra_CV"].to_numpy()
    extra = cv["extra_CV"].to_numpy()
    sys_arr = cv["system"].astype(str).to_numpy()
    nframes = len(cv)

    xedges = np.arange(np.floor(intra.min()), np.ceil(intra.max()) + GRID_BW, GRID_BW)
    yedges = np.arange(np.floor(extra.min()), np.ceil(extra.max()) + GRID_BW, GRID_BW)
    nx, ny = len(xedges) - 1, len(yedges) - 1
    ix = np.clip(np.digitize(intra, xedges) - 1, 0, nx - 1)
    iy = np.clip(np.digitize(extra, yedges) - 1, 0, ny - 1)
    cell = ix * ny + iy

    members_all = {}
    for i, c in enumerate(cell):
        members_all.setdefault(int(c), []).append(i)
    occ = [c for c in sorted(members_all) if len(members_all[c]) >= MIN_POP]
    dropped = [c for c in sorted(members_all) if len(members_all[c]) < MIN_POP]
    n_drop_frames = sum(len(members_all[c]) for c in dropped)
    if not occ:
        sys.exit("no cells with population >= %d" % MIN_POP)
    members0 = [members_all[c] for c in occ]
    members_k = [[m[k::NSTRIDE] for m in members0] for k in range(NSTRIDE)]
    ngrid = len(occ)
    xc = 0.5 * (xedges[:-1] + xedges[1:])
    yc = 0.5 * (yedges[:-1] + yedges[1:])

    print("source   : %s" % SRC_DIR)
    print("grid     : bw=%.2f, occupied=%d, kept(>=%d)=%d, dropped=%d (%d frames)"
          % (GRID_BW, len(members_all), MIN_POP, ngrid, len(dropped), n_drop_frames))
    print("output   : %s" % OUT_BASE)
    for k, mk in enumerate(members_k, start=1):
        nmin = min(len(x) for x in mk)
        print("  set%d frames/cell min=%d mean=%.1f" % (k, nmin, np.mean([len(x) for x in mk])))

    for s in SETS:
        d = os.path.join(OUT_BASE, s)
        if os.path.isdir(d) and os.listdir(d) and not FORCE:
            sys.exit("%s exists and is not empty (FORCE=1 to overwrite)" % d)
        os.makedirs(d, exist_ok=True)

    files = []
    for prefix in PREFIXES:
        files.extend(res_files(prefix))
    if not files:
        sys.exit("no .tmp files in %s" % SRC_DIR)

    # set -> filename -> mean vector (filled file by file)
    acc = {s: {} for s in SETS}
    for n, f in enumerate(files, 1):
        vals = np.loadtxt(f)
        if vals.shape[0] != nframes:
            sys.exit("%s has %d rows, expected %d" % (os.path.basename(f), vals.shape[0], nframes))
        name = os.path.basename(f)
        acc["set0"][name] = np.array([vals[idx].mean() for idx in members0])
        for k, mk in enumerate(members_k, start=1):
            acc["set%d" % k][name] = np.array([vals[idx].mean() for idx in mk])
        if n % 20 == 0 or n == len(files):
            print("  averaged %d/%d files" % (n, len(files)))

    counts = {
        "set0": np.array([len(m) for m in members0], dtype=float),
    }
    for k, mk in enumerate(members_k, start=1):
        counts["set%d" % k] = np.array([len(m) for m in mk], dtype=float)

    mem_for = {"set0": members0}
    for k, mk in enumerate(members_k, start=1):
        mem_for["set%d" % k] = mk

    summary = ["bw=%.2f MIN_POP=%d kept_cells=%d dropped_cells=%d dropped_frames=%d"
               % (GRID_BW, MIN_POP, ngrid, len(dropped), n_drop_frames), ""]
    for s in SETS:
        w = write_grid(os.path.join(OUT_BASE, s), acc[s], counts[s], xc, yc, ny, occ,
                       sys_arr, mem_for[s])
        gd = pd.read_csv(os.path.join(OUT_BASE, s, "grid_definition.dat"), sep="\t")
        p_of = float(gd.loc[gd.dom_system == "WT", "init_weight"].sum() / gd.init_weight.sum())
        n_of = int((gd.dom_system == "WT").sum())
        print("%s: cells=%d  frames=%d  P_OF(init)=%.4f  OF_cells=%d IF_cells=%d  wsum=%.4f"
              % (s, ngrid, int(counts[s].sum()), p_of, n_of, ngrid - n_of, w.sum()))
        summary.append("%s  frames=%d  P_OF=%.4f  OF_cells=%d  IF_cells=%d"
                       % (s, int(counts[s].sum()), p_of, n_of, ngrid - n_of))
    with open(os.path.join(OUT_BASE, "cell_summary.txt"), "w") as out:
        out.write("\n".join(summary) + "\n")


if __name__ == "__main__":
    main()
