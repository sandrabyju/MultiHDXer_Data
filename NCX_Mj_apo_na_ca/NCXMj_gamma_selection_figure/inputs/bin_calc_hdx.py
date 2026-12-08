#!/usr/bin/env python
"""
Bin per-residue Contacts/Hbonds data onto a 2D grid of
outward contacts (OC) vs inward contacts (IC).

For each populated bin, averages the per-residue values across
all frames in that bin. Outputs:
  - New Contacts/Hbonds .tmp files (one line per populated bin)
  - Intrinsic_rates.dat (copied)
  - bin_weights.dat (frame count per bin = initial weights for reweighting)
  - bin_info.npz (bin edges, centers, frame assignments)

Usage:
  python bin_calc_hdx.py \
    --contacts contacts_combined.dat \
    --col_oc 1 --col_ic 2 \
    --datadir out_na_apo_combined \
    --outdir out_na_apo_binned \
    --nbins 50
"""

import numpy as np
import argparse
import os
import glob
import shutil


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--contacts", required=True,
                        help="Contacts file with OC,IC per frame")
    parser.add_argument("--col_oc", type=int, default=1,
                        help="Column index for outward contacts (0-based)")
    parser.add_argument("--col_ic", type=int, default=2,
                        help="Column index for inward contacts (0-based)")
    parser.add_argument("--datadir", required=True,
                        help="Directory with per-residue .tmp files")
    parser.add_argument("--outdir", required=True,
                        help="Output directory for binned data")
    parser.add_argument("--nbins", type=int, default=50,
                        help="Number of bins per dimension")
    args = parser.parse_args()

    os.makedirs(args.outdir, exist_ok=True)

    # Load contacts
    print("Loading contacts...")
    cdata = np.loadtxt(args.contacts, comments='#')
    oc = cdata[:, args.col_oc]
    ic = cdata[:, args.col_ic]
    nframes = len(oc)
    print(f"  Frames: {nframes}")
    print(f"  OC range: [{oc.min():.2f}, {oc.max():.2f}]")
    print(f"  IC range: [{ic.min():.2f}, {ic.max():.2f}]")

    # Define bin edges
    oc_edges = np.linspace(oc.min(), oc.max() + 1e-10, args.nbins + 1)
    ic_edges = np.linspace(ic.min(), ic.max() + 1e-10, args.nbins + 1)

    # Assign each frame to a 2D bin
    oc_idx = np.digitize(oc, oc_edges) - 1
    ic_idx = np.digitize(ic, ic_edges) - 1
    oc_idx = np.clip(oc_idx, 0, args.nbins - 1)
    ic_idx = np.clip(ic_idx, 0, args.nbins - 1)

    # Linear bin index
    bin_id = oc_idx * args.nbins + ic_idx

    # Find populated bins
    unique_bins, inverse, counts = np.unique(bin_id, return_inverse=True, return_counts=True)
    n_populated = len(unique_bins)
    print(f"  Bins: {args.nbins}x{args.nbins} = {args.nbins**2}")
    print(f"  Populated bins: {n_populated}")

    # Build frame->bin mapping
    bin_frames = {}
    for i, b in enumerate(bin_id):
        bin_frames.setdefault(b, []).append(i)

    # Sorted bin order
    sorted_bins = sorted(bin_frames.keys())
    bin_to_outidx = {b: i for i, b in enumerate(sorted_bins)}

    # Bin weights = number of frames per bin
    bin_weights = np.array([len(bin_frames[b]) for b in sorted_bins], dtype=float)
    np.savetxt(os.path.join(args.outdir, "bin_weights.dat"), bin_weights, fmt="%.6f")
    print(f"  Bin weights saved ({n_populated} values, sum={bin_weights.sum():.0f})")

    # Process per-residue files
    print("\nProcessing per-residue files...")
    for prefix in ["Contacts", "Hbonds"]:
        pattern = os.path.join(args.datadir, f"{prefix}_chain_0_res_*.tmp")
        files = sorted(glob.glob(pattern))
        print(f"  {prefix}: {len(files)} residue files")

        for fpath in files:
            basename = os.path.basename(fpath)
            data = np.loadtxt(fpath)

            if len(data) != nframes:
                # Handle res_304 truncation
                if len(data) > nframes:
                    data = data[:nframes]
                else:
                    print(f"    WARNING: {basename} has {len(data)} lines, expected {nframes}")
                    continue

            # Average within each bin
            binned = np.zeros(n_populated)
            for out_i, b in enumerate(sorted_bins):
                frame_indices = bin_frames[b]
                binned[out_i] = data[frame_indices].mean()

            np.savetxt(os.path.join(args.outdir, basename), binned, fmt="%.8f")

    # Copy intrinsic rates
    for rates_name in glob.glob(os.path.join(args.datadir, "*Intrinsic_rates.dat")):
        shutil.copy2(rates_name, os.path.join(args.outdir, "Intrinsic_rates.dat"))
        print(f"  Copied: {os.path.basename(rates_name)}")
        break

    # Save bin metadata
    bin_oc_centers = (oc_edges[:-1] + oc_edges[1:]) / 2
    bin_ic_centers = (ic_edges[:-1] + ic_edges[1:]) / 2
    np.savez(os.path.join(args.outdir, "bin_info.npz"),
             oc_edges=oc_edges, ic_edges=ic_edges,
             oc_centers=bin_oc_centers, ic_centers=bin_ic_centers,
             nbins=args.nbins, nframes=nframes,
             n_populated=n_populated,
             sorted_bins=np.array(sorted_bins),
             bin_weights=bin_weights,
             frame_bin_assignment=bin_id)

    print(f"\nDone. Output in: {args.outdir}")
    print(f"  {n_populated} binned 'frames' (from {nframes} original)")
    print(f"  Use bin_weights.dat as iniweights for reweighting")


if __name__ == "__main__":
    main()
