#!/usr/bin/env python3
"""
Find Ca-Ca pairs that genuinely make/break a contact between the two LeuT states,
i.e. pairs that CROSS the switching region rather than just having a large delta.

Physics (agreed):
  INTRAcellular gate is CLOSED in the outward-facing state (3TT1) and OPEN in the
  inward-facing state (3TT3). So an intra contact is SHORT in OF, LONG in IF:
        d_OF < CONTACT_CUT  AND  d_IF > BROKEN_CUT
  EXTRAcellular gate is the opposite (open in OF, closed in IF):
        d_IF < CONTACT_CUT  AND  d_OF > BROKEN_CUT

Requires: MDAnalysis, numpy, pandas
"""

import numpy as np
import pandas as pd
import MDAnalysis as mda
from MDAnalysis.lib.distances import distance_array

# ---------------------------------------------------------------- config
OF_PDB = "3TT1_protein_chainA.pdb"  # outward-facing (WT)
IF_PDB = "3TT3_protein_chainA.pdb"  # inward-facing (mutant)

CONTACT_CUT = 9.0      # Angstrom: "in contact" in the state where the gate is closed
BROKEN_CUT  = 11.0     # Angstrom: "broken" in the state where the gate is open

# side="intra" -> contact expected in OF (3TT1); broken in IF (3TT3)
# side="extra" -> contact expected in IF (3TT3); broken in OF (3TT1)
SETS = [
    # (side,    set,   region1,         region2)
    ("intra",  "I1",  range(11, 26),   range(255, 269)),
    ("intra",  "I2",  range(11, 26),   range(345, 371)),
    ("intra",  "I3",  range(11, 26),   range(191, 201)),
    ("extra",  "E1",  range(244, 256),   range(400, 416)),
    ("extra",  "E2",  range(308, 326),   range(399, 416)),
]
# ----------------------------------------------------------------


def ca_positions(pdb, label):
    u = mda.Universe(pdb)
    ca = u.select_atoms("name CA and protein")
    print(f"{label}: {pdb}")
    print(f"    {ca.n_atoms} CA, resid {ca.resids.min()}-{ca.resids.max()}, "
          f"segids {sorted(set(ca.segids))}")
    pos = {}
    for res, xyz in zip(ca.resids, ca.positions):
        if res not in pos:
            pos[res] = xyz
    return pos


def report_missing(pos, label):
    wanted = set()
    for _, _, r1, r2 in SETS:
        wanted |= set(r1) | set(r2)
    missing = sorted(wanted - set(pos))
    if missing:
        print(f"!! WARNING: {label} missing CA for {missing} (pairs skipped)")
    return set(pos)


print("Loading structures")
print("-" * 70)
of = ca_positions(OF_PDB, "OF/3TT1")
inw = ca_positions(IF_PDB, "IF/3TT3")
print()
usable = report_missing(of, "OF/3TT1") & report_missing(inw, "IF/3TT3")

# ---------------------------------------------------------------- distances
records = []
for side, setname, r1, r2 in SETS:
    idx1 = [i for i in r1 if i in usable]
    idx2 = [j for j in r2 if j in usable]
    if not idx1 or not idx2:
        print(f"!! set {setname}: no usable residues, skipped")
        continue

    A_of = np.array([of[i]  for i in idx1], dtype=np.float32)
    B_of = np.array([of[j]  for j in idx2], dtype=np.float32)
    A_if = np.array([inw[i] for i in idx1], dtype=np.float32)
    B_if = np.array([inw[j] for j in idx2], dtype=np.float32)

    D_of = distance_array(A_of, B_of)
    D_if = distance_array(A_if, B_if)

    for a, i in enumerate(idx1):
        for b, j in enumerate(idx2):
            d_of, d_if = float(D_of[a, b]), float(D_if[a, b])

            if side == "intra":       # contact in OF, broken in IF
                is_switch = (d_of < CONTACT_CUT) and (d_if > BROKEN_CUT)
                d_contact, d_broken = d_of, d_if
            else:                     # extra: contact in IF, broken in OF
                is_switch = (d_if < CONTACT_CUT) and (d_of > BROKEN_CUT)
                d_contact, d_broken = d_if, d_of

            records.append(dict(
                side=side, set=setname, i=i, j=j,
                d_of=d_of, d_if=d_if,
                d_contact=d_contact, d_broken=d_broken,
                delta=d_if - d_of,
                is_switch=is_switch,
            ))

df = pd.DataFrame(records)

# ---------------------------------------------------------------- switching pairs
print("\n" + "=" * 70)
print(f"SWITCHING pairs  (contact < {CONTACT_CUT} A, broken > {BROKEN_CUT} A)")
print("=" * 70)

hits = df[df.is_switch].sort_values("d_contact")   # tightest contact first
if hits.empty:
    print("None. No pair in these regions crosses the switching window.")
    print("Loosen the cutoffs, or these regions are lever arms, not contacts.")
else:
    print(hits[["side", "set", "i", "j", "d_of", "d_if", "d_contact", "d_broken"]]
          .to_string(index=False, float_format=lambda x: f"{x:7.2f}"))
    print(f"\n{len(hits)} switching pairs. Residues involved:")
    for side in hits.side.unique():
        h = hits[hits.side == side]
        print(f"  {side}: region1 {sorted(set(h.i))}")
        print(f"  {side}: region2 {sorted(set(h.j))}")

# ---------------------------------------------------------------- near-misses
print("\n" + "-" * 70)
print("NEAR-MISSES (contact side ok, broken side between cutoffs) -- for tuning")
print("-" * 70)
near = df[(~df.is_switch) &
          (df.d_contact < CONTACT_CUT) &
          (df.d_broken > CONTACT_CUT)].sort_values("d_broken", ascending=False)
if near.empty:
    print("none")
else:
    print(near[["side", "set", "i", "j", "d_of", "d_if", "d_contact", "d_broken"]]
          .head(20).to_string(index=False, float_format=lambda x: f"{x:7.2f}"))

# ---------------------------------------------------------------- per-set sanity
print("\n" + "-" * 70)
print("PER-SET MEANS (sign check)")
print("-" * 70)
summary = (df.groupby(["side", "set"])
             .agg(npairs=("delta", "size"),
                  mean_OF=("d_of", "mean"),
                  mean_IF=("d_if", "mean"),
                  mean_delta=("delta", "mean"),
                  n_switch=("is_switch", "sum"))
             .reset_index())
print(summary.to_string(index=False, float_format=lambda x: f"{x:8.2f}"))
print("\n  intra expects mean_OF < mean_IF (short in OF, long in IF)")
print("  extra expects mean_OF > mean_IF (long in OF, short in IF)")

df.sort_values(["side", "d_contact"]).to_csv("contact_switch.csv", index=False,
                                             float_format="%.3f")
print("\nWrote contact_switch.csv")
