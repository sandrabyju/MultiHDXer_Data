#!/usr/bin/env python

# Average the per-residue synthetic deuterated fractions over nonoverlapping segments

import numpy as np
import os

# ---------- CONFIGURE THESE ----------

HERE = os.path.dirname(os.path.abspath(__file__))

# By-residue deuterated fractions files (loss-free and with simulated deuterium loss)
RESIDUE_FILES = [
    "exp_artificial_60_closed_40_open.dat",
    "exp_artificial_40_closed_60_open.dat",
    "exp_artificial_60_closed_40_open_scaled.dat",
    "exp_artificial_40_closed_60_open_scaled.dat",
]

# Output directory
OUTPUT_DIR = os.path.join(HERE, "segments")

# Segment sizes to generate (segment size 1 = the per-residue files themselves)
SEG_SIZES = [5, 10, 15, 20, 50]

# Residue range
RES_START = 1
RES_END = 310

# ---------- MAIN ----------

os.makedirs(OUTPUT_DIR, exist_ok=True)

for residue_file in RESIDUE_FILES:
    # Column 0 = residue ID, columns 1-5 = dfracs at each timepoint
    dfrac_byres = np.loadtxt(os.path.join(HERE, residue_file), usecols=(1, 2, 3, 4, 5, 6))
    n_times = dfrac_byres.shape[1] - 1  # First column is residue ID
    output_prefix = residue_file[:-len(".dat")] + "_"

    for segsize in SEG_SIZES:
        startres = list(range(RES_START, RES_END, segsize - 1))
        endres = list(range(segsize, RES_END, segsize - 1))

        startres.pop(-1)
        endres.pop(-1)
        endres.append(RES_END)

        outfile = os.path.join(OUTPUT_DIR, f"{output_prefix}{segsize}.dat")

        n_segs = 0
        with open(outfile, 'w') as f:
            f.write(f"# Res1 Res2, Time = 0.167, 1.0, 10.0, 60.0, 120.0 / min (segsize={segsize})\n")
            for segstart, segend in zip(startres, endres):
                segdfracs = np.zeros(n_times)
                nres = 0
                for r in range(segstart + 1, segend + 1):  # Skip first residue
                    try:
                        segdfracs += dfrac_byres[np.where(dfrac_byres[:, 0] == r)][0, 1:]
                        nres += 1
                    except IndexError:
                        continue
                if nres > 0:
                    segdfracs /= nres
                    segs = np.array([segstart, segend])
                    _ = np.concatenate((segs, segdfracs))
                    np.savetxt(f, _[np.newaxis, :], fmt="%3d %3d" + " %8.5f" * n_times)
                    n_segs += 1

        print(f"segsize={segsize:3d}: {n_segs} segments -> {outfile}")
