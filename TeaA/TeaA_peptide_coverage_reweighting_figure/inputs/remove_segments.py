#!/usr/bin/env python3
"""
Remove the 10-residue peptides with the largest deuteration difference between
the two datasets (40% open / 60% closed and 60% open / 40% closed).

Peptides are ranked by the mean absolute difference in deuterated fraction
between the two datasets across time points, and the top X% are removed.
  - Deuterium-loss data (multi-ensemble inputs): ranked by the scaled data
  - Loss-free data (conventional HDXer inputs): ranked by the loss-free data

Usage:
    python3 remove_segments.py
"""

import numpy as np
import os

# ---------- CONFIGURE THESE ----------

HERE = os.path.dirname(os.path.abspath(__file__))

# (dataset 1 file, dataset 2 file, ranking file name)
PAIRS = [
    ("exp_artificial_60_closed_40_open_scaled_10.dat",
     "exp_artificial_40_closed_60_open_scaled_10.dat",
     "segment_deltaD_ranking_scaled.dat"),
    ("exp_artificial_60_closed_40_open_10.dat",
     "exp_artificial_40_closed_60_open_10.dat",
     "segment_deltaD_ranking_lossfree.dat"),
]

# Number of columns before dfrac data (seg_start, seg_end)
N_HEADER_COLS = 2

# Removal levels: remove top X% of segments by delta D
REMOVAL_PERCENTAGES = [10, 20, 30, 40, 50, 70]

# Output directory
OUTPUT_DIR = os.path.join(HERE, "removed")

# ---------- MAIN ----------


def write_seg_file(filepath, segments, dfracs):
    with open(filepath, 'w') as f:
        for seg, row in zip(segments, dfracs):
            line = f"{seg[0]:3d} {seg[1]:3d}"
            for d in row:
                line += f" {d:8.5f}"
            f.write(line + "\n")


def main():
    os.makedirs(OUTPUT_DIR, exist_ok=True)

    for file1, file2, ranking_name in PAIRS:
        data1 = np.loadtxt(os.path.join(HERE, file1))
        data2 = np.loadtxt(os.path.join(HERE, file2))

        segments = data1[:, :N_HEADER_COLS].astype(int)
        dfracs1 = data1[:, N_HEADER_COLS:]
        dfracs2 = data2[:, N_HEADER_COLS:]
        n_segs, n_times = dfracs1.shape
        seg_lengths = segments[:, 1] - segments[:, 0] + 1

        # Rank segments by mean delta D (descending)
        delta_d_per_time = np.abs(dfracs1 - dfracs2)
        delta_d_mean = np.mean(delta_d_per_time, axis=1)
        rank_order = np.argsort(delta_d_mean)[::-1]

        with open(os.path.join(OUTPUT_DIR, ranking_name), 'w') as f:
            f.write("# Rank  Seg_start  Seg_end  Length  Mean_deltaD")
            for t in range(n_times):
                f.write(f"  deltaD_t{t+1}")
            f.write("\n")
            for rank, idx in enumerate(rank_order):
                f.write(f"{rank+1:5d}  {segments[idx, 0]:5d}  {segments[idx, 1]:5d}  {seg_lengths[idx]:4d}  {delta_d_mean[idx]:8.5f}")
                for t in range(n_times):
                    f.write(f"  {delta_d_per_time[idx, t]:8.5f}")
                f.write("\n")

        for pct in REMOVAL_PERCENTAGES:
            n_remove = max(1, int(np.ceil(n_segs * pct / 100.0)))
            removed = set(rank_order[:n_remove])
            kept = np.array([i for i in range(n_segs) if i not in removed])

            for fname, dfracs in ((file1, dfracs1), (file2, dfracs2)):
                out = os.path.join(OUTPUT_DIR, f"{fname[:-len('.dat')]}_remove{pct}pct.dat")
                write_seg_file(out, segments[kept], dfracs[kept])

            print(f"{ranking_name}: remove {pct:2d}% -> {len(kept)} of {n_segs} segments kept")


if __name__ == "__main__":
    main()
