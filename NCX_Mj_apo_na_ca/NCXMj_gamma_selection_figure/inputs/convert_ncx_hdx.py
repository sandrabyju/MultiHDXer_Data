#!/usr/bin/env python3
"""
Convert NCX HDX data (NCX_HDX.xlsx) to HDXer input format.

Tabs used: WT-apo, WT-Na, WT-Ca
Time points: 15s, 120s, 1200s -> 0.25, 2.0, 20.0 min
Output: dfrac = Mean D% / 100 (no back-exchange correction)
"""

import os
import pandas as pd
import numpy as np

FD = 1.0  # fraction of deuterium in the labeling buffer

SHEETS = ["WT-apo", "WT-Na", "WT-Ca"]
TIME_SECONDS = [15, 120, 1200]
TIME_MINUTES = [t / 60.0 for t in TIME_SECONDS]
MEAN_DPCT_COLS = [14, 24, 34]  # column indices for Mean D% at each time point


def parse_sheet(xl, sheet_name):
    """
    Parse an NCX HDX sheet into a clean DataFrame with columns:
      State, Start, End, Sequence, Charge, MaxD, MeanDpct_t1, MeanDpct_t2, MeanDpct_t3
    Excludes rows where any Mean D% is NaN.
    """
    df = pd.read_excel(xl, sheet_name=sheet_name, header=None)

    rows = []
    for i in range(2, df.shape[0]):
        mean_dpcts = [df.iloc[i, c] for c in MEAN_DPCT_COLS]

        if any(pd.isna(v) for v in mean_dpcts):
            continue

        rows.append({
            "State": df.iloc[i, 0],
            "Start": int(df.iloc[i, 1]),
            "End": int(df.iloc[i, 2]),
            "Sequence": df.iloc[i, 3],
            "Charge": int(df.iloc[i, 4]),
            "MaxD": int(df.iloc[i, 5]),
            "MeanDpct_15s": float(mean_dpcts[0]),
            "MeanDpct_120s": float(mean_dpcts[1]),
            "MeanDpct_1200s": float(mean_dpcts[2]),
        })

    return pd.DataFrame(rows)


def write_hdxer_file(filepath, df, time_minutes, fD=FD):
    start_width = max(len(str(s)) for s in df["Start"])
    end_width = max(len(str(e)) for e in df["End"])

    dpct_cols = ["MeanDpct_15s", "MeanDpct_120s", "MeanDpct_1200s"]

    with open(filepath, "w") as f:
        exp_strs = " ".join(f"{t:.3f}" for t in time_minutes)
        f.write(f"# Exposure times (min): {exp_strs}\n")

        for _, row in df.iterrows():
            start_str = str(row["Start"]).rjust(start_width)
            end_str = str(row["End"]).ljust(end_width)

            vals = [row[c] / (100.0 * fD) for c in dpct_cols]
            val_strs = "  ".join(f"{v:.5f}" for v in vals)
            f.write(f"{start_str} {end_str}  {val_strs}\n")


if __name__ == "__main__":
    base = os.path.dirname(os.path.abspath(__file__))
    xlsx = os.path.join(base, "NCX_HDX.xlsx")
    output_dir = base
    os.makedirs(output_dir, exist_ok=True)

    fD = FD
    print(f"fD (buffer deuterium fraction): {fD}")
    print(f"Time points: {TIME_SECONDS} s -> {[f'{t:.2f}' for t in TIME_MINUTES]} min")

    xl = pd.ExcelFile(xlsx)

    parsed = {}
    for sheet in SHEETS:
        print(f"\nParsing '{sheet}' ...")
        df = parse_sheet(xl, sheet)
        parsed[sheet] = df
        print(f"  Valid segments: {len(df)}")
        print(f"  Segments: {list(zip(df['Start'], df['End']))}")

    # Find common segments across all 3 sheets
    seg_sets = [
        set(zip(parsed[s]["Start"], parsed[s]["End"])) for s in SHEETS
    ]
    common = sorted(seg_sets[0] & seg_sets[1] & seg_sets[2])
    print(f"\nCommon segments across all 3 sheets: {len(common)}")

    for sheet in SHEETS:
        extras = set(zip(parsed[sheet]["Start"], parsed[sheet]["End"])) - set(common)
        if extras:
            print(f"  Excluded from {sheet} (not in all 3): {sorted(extras)}")

    # Filter to common segments only and sort
    for sheet in SHEETS:
        df = parsed[sheet]
        df = df[
            df.apply(lambda r: (r["Start"], r["End"]) in set(common), axis=1)
        ].sort_values(["Start", "End"]).reset_index(drop=True)
        parsed[sheet] = df

    # Write output files
    print()
    for sheet in SHEETS:
        label = sheet.replace("-", "_")
        fpath = os.path.join(output_dir, f"{label}_fracD.dat")
        write_hdxer_file(fpath, parsed[sheet], TIME_MINUTES, fD=fD)
        print(f"Written: {os.path.basename(fpath)} ({len(parsed[sheet])} segments)")

    print("\nDone.")
