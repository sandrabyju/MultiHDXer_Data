#!/usr/bin/env python
"""
Generate equal-population initial weights at the bin level.
Each state (open/semi-occluded/occluded) gets 1/3 of total weight.
Within each state, bins keep their relative frame-count proportions
(from bin_weights), but are scaled so each state's total is equal.

Usage:
  python gen_equal_pop_bin_weights.py \
    --bin_info bin_info.npz \
    --low 9 --high 15 \
    --outfile eqpop_bin_weights.dat
"""

import numpy as np
import argparse


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--bin_info", required=True,
                        help="bin_info.npz from bin_calc_hdx.py")
    parser.add_argument("--low", type=float, default=9.0)
    parser.add_argument("--high", type=float, default=15.0)
    parser.add_argument("--outfile", required=True)
    args = parser.parse_args()

    info = np.load(args.bin_info, allow_pickle=True)
    nbins = int(info['nbins'])
    oc_centers = info['oc_centers']
    sorted_bins = info['sorted_bins']
    n_populated = int(info['n_populated'])
    bin_weights = info['bin_weights']

    # Classify each populated bin by its OC center
    mask_open = np.zeros(n_populated, dtype=bool)
    mask_semi = np.zeros(n_populated, dtype=bool)
    mask_occ = np.zeros(n_populated, dtype=bool)

    for idx, blin in enumerate(sorted_bins):
        oc_i = blin // nbins
        oc_val = oc_centers[oc_i]
        if oc_val < args.low:
            mask_open[idx] = True
        elif oc_val > args.high:
            mask_occ[idx] = True
        else:
            mask_semi[idx] = True

    n_open = mask_open.sum()
    n_semi = mask_semi.sum()
    n_occ = mask_occ.sum()

    # Original frame counts per state
    frames_open = bin_weights[mask_open].sum()
    frames_semi = bin_weights[mask_semi].sum()
    frames_occ = bin_weights[mask_occ].sum()
    total_frames = bin_weights.sum()

    print(f"Populated bins: {n_populated}")
    print(f"  open (OC < {args.low}):              {n_open} bins, {frames_open:.0f} frames ({frames_open/total_frames*100:.1f}%)")
    print(f"  semi-occluded ({args.low} <= OC <= {args.high}): {n_semi} bins, {frames_semi:.0f} frames ({frames_semi/total_frames*100:.1f}%)")
    print(f"  occluded (OC > {args.high}):            {n_occ} bins, {frames_occ:.0f} frames ({frames_occ/total_frames*100:.1f}%)")

    # Scale bin_weights within each state so each state's total = n_populated / 3
    weights = np.zeros(n_populated)
    target_per_state = n_populated / 3.0

    if n_open > 0 and frames_open > 0:
        weights[mask_open] = bin_weights[mask_open] * (target_per_state / frames_open)
    if n_semi > 0 and frames_semi > 0:
        weights[mask_semi] = bin_weights[mask_semi] * (target_per_state / frames_semi)
    if n_occ > 0 and frames_occ > 0:
        weights[mask_occ] = bin_weights[mask_occ] * (target_per_state / frames_occ)

    print(f"\nEqual-population bin weights (preserving within-state bin proportions):")
    print(f"  sum(weights) = {weights.sum():.1f} (should be {n_populated})")
    print(f"  open total weight:  {weights[mask_open].sum():.1f}")
    print(f"  semi total weight:  {weights[mask_semi].sum():.1f}")
    print(f"  occ total weight:   {weights[mask_occ].sum():.1f}")
    print(f"  unique values: {len(np.unique(weights))}")

    np.savetxt(args.outfile, weights, fmt="%.10f")
    print(f"\nSaved: {args.outfile}")


if __name__ == "__main__":
    main()
