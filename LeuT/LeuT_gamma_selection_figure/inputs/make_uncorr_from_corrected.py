#!/usr/bin/env python3
"""Build BE-UNcorrected dfrac files from the old back-exchange-CORRECTED files.

The old corrected files store, per peptide/time, the corrected fraction
    C(t) = Uptake(t) / Uptake(500 min)
Using MaxUptake and the fully-deuterated control Uptake(500) from the raw
DynamX CSVs, the uncorrected fraction (relative to theoretical max x fD) is
    F(t) = Uptake(t) / (MaxUptake * fD) = C(t) * Uptake(500) / (MaxUptake * fD)
i.e. each peptide's corrected fractions are multiplied by the per-peptide factor
    k = Uptake(500) / (MaxUptake * fD).

This reproduces the fracD values but for exactly the segment set present in the
old corrected files. Output uses the same segment format
('#Startres Endres 0.167 1 10 120 min', then 'start end <v1..v4>').

Usage:
    python make_uncorr_from_corrected.py [fD]      # fD defaults to 0.9 (env FD)
"""
import os
import sys
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
FD = float(sys.argv[1]) if len(sys.argv) > 1 else float(os.environ.get("FD", "0.9"))
FULL_TIME = 500.0

# (old corrected file, raw CSV, output uncorrected file) per protein
JOBS = [
    ("LeuT_WT_expt_commonsegs.dat",
     "for_TD_correction.csv",
     "LeuT_WT_expt_commonsegs_uncorr.dat"),
    ("LeuT_Y268A_expt_commonsegs.dat",
     "for_TD_correction_YA.csv",
     "LeuT_Y268A_expt_commonsegs_uncorr.dat"),
]


def read_times(path):
    with open(path) as fh:
        for line in fh:
            if line.strip().startswith("#"):
                out = []
                for t in line.strip().lstrip("#").split():
                    try:
                        out.append(float(t))
                    except ValueError:
                        pass
                return out
    return []


def read_corrected(path, ntimes):
    arr = np.atleast_2d(np.loadtxt(path, comments="#"))
    return arr[:, :2].astype(int), arr[:, 2:2 + ntimes]


def peptide_factors(csv_path):
    """Per-peptide k = Uptake(500) / (MaxUptake * fD), keyed by (Start, End)."""
    df = pd.read_csv(csv_path)
    df.columns = [c.strip() for c in df.columns]
    factors = {}
    for (start, end), sub in df.groupby(["Start", "End"], sort=False):
        maxu = float(sub["MaxUptake"].iloc[0])
        d = (sub["Exposure"] - FULL_TIME).abs()
        i = d.idxmin()
        u500 = float(sub.loc[i, "Uptake"]) if d.loc[i] <= max(0.5, 0.05 * FULL_TIME) else np.nan
        denom = maxu * FD
        factors[(int(start), int(end))] = (u500 / denom) if (denom and np.isfinite(u500)) else np.nan
    return factors


def main():
    print("fD = %g ; full-D control = %g min" % (FD, FULL_TIME))
    for corr_rel, csv_rel, out_rel in JOBS:
        corr = os.path.join(HERE, corr_rel)
        out = os.path.join(HERE, out_rel)
        times = read_times(corr)
        segs, cfrac = read_corrected(corr, len(times))
        factors = peptide_factors(os.path.join(HERE, csv_rel))

        hdr = "#Startres Endres " + " ".join("%g" % t for t in times) + " min"
        missing = []
        with open(out, "w") as fo:
            fo.write(hdr + "\n")
            for (s, e), row in zip(segs, cfrac):
                k = factors.get((int(s), int(e)), np.nan)
                if not np.isfinite(k):
                    missing.append((int(s), int(e)))
                vals = row * k
                fo.write("%d %d\t%s\n" % (s, e, "\t".join("%.9g" % v for v in vals)))
        print("wrote %s (%d segments)%s"
              % (out, len(segs), ("  MISSING factors for %s" % missing) if missing else ""))


if __name__ == "__main__":
    main()
