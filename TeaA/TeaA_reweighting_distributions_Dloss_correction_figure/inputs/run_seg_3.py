#!/usr/bin/env python3
"""Generate segment-averaged experiment files (scaled and unscaled) for the 100% closed/open/intermediate datasets."""
import numpy as np
import os

GEN = "/scratch/g/fmarinelli/sbyju/HDX_systems/HDX_TeAA/generate_artificial_data"
DATASETS = []
for state in ("closed", "open", "intermediate"):
    for suffix in ("", "_scaled"):
        name = f"exp_artificial_100_{state}{suffix}"
        DATASETS.append((name, f"{GEN}/artificial_100_{state}/{name}.dat"))

SEG_SIZES = [10]
RES_START, RES_END = 1, 310
OUTPUT_DIR = "./"

for name, filepath in DATASETS:
    dfrac_byres = np.loadtxt(filepath, usecols=(1, 2, 3, 4, 5, 6))
    n_times = dfrac_byres.shape[1] - 1

    for segsize in SEG_SIZES:
        startres = list(range(RES_START, RES_END, segsize - 1))
        endres = list(range(segsize, RES_END, segsize - 1))
        startres.pop(-1)
        endres.pop(-1)
        endres.append(RES_END)

        outfile = os.path.join(OUTPUT_DIR, f"{name}_{segsize}.dat")
        n_segs = 0
        with open(outfile, 'w') as f:
            f.write(f"# Res1 Res2, Time = 0.167, 1.0, 10.0, 60.0, 120.0 / min (segsize={segsize})\n")
            for segstart, segend in zip(startres, endres):
                segdfracs = np.zeros(n_times)
                nres = 0
                for r in range(segstart + 1, segend + 1):
                    try:
                        segdfracs += dfrac_byres[np.where(dfrac_byres[:, 0] == r)][0, 1:]
                        nres += 1
                    except IndexError:
                        continue
                if nres > 0:
                    segdfracs /= nres
                    vals = np.array([segstart, segend])
                    row = np.concatenate((vals, segdfracs))
                    np.savetxt(f, row[np.newaxis, :], fmt="%3d %3d" + " %8.5f" * n_times)
                    n_segs += 1
        print(f"  {name}_{segsize}: {n_segs} segments -> {outfile}")

print("\nDone generating segment-averaged files.")
