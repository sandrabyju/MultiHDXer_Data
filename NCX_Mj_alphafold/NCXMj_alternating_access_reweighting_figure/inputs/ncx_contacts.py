#!/usr/bin/env python3
"""
Intracellular and extracellular protein-protein contacts of NCX_Mj for every
frame of a trajectory, as defined in Marinelli & Faraldo-Gomez, PNAS 2024
(SI Eq. 6): sum over all Ca-Ca pairs between two residue sets of

    s(r) = [1 - (r/r0)^4] / [1 - (r/r0)^8],   r0 = 7 A

    python ncx_contacts.py ref_f40.gro all_prod.dcd contacts_prod.csv

Frame i of the output is row i of rmsd_prod_all.csv.
"""

import sys
import numpy as np
import MDAnalysis as mda

INTRA_A = [17, 20, 21, 24, 25, 42, 43, 46, 47, 48, 50]          # TM1-TM2
INTRA_B = [211, 212, 213, 215, 216, 219, 220, 231, 232, 235, 236]  # TM7-TM8
EXTRA_A = [176, 179, 180, 183, 184, 201, 202, 205, 206, 207, 209]  # TM6-TM7
EXTRA_B = [52, 53, 54, 56, 57, 60, 61, 72, 73, 76, 77]          # TM2-TM3
R0 = 7.0


def ca(u, resids):
    sel = u.select_atoms("name CA and resid " + " ".join(map(str, resids)))
    if sel.n_atoms != len(resids):
        sys.exit(f"expected {len(resids)} CA atoms, found {sel.n_atoms}")
    return sel


def contacts(a, b):
    x = np.linalg.norm(a.positions[:, None] - b.positions[None], axis=2) / R0
    return (1 / (1 + x**4)).sum()   # same as (1 - x^4)/(1 - x^8), no 0/0 at r0


top, traj, out = sys.argv[1:4]
u = mda.Universe(top, traj)
ia, ib = ca(u, INTRA_A), ca(u, INTRA_B)
ea, eb = ca(u, EXTRA_A), ca(u, EXTRA_B)
print(f"{len(u.trajectory)} frames")

with open(out, "w") as fh:
    fh.write("frame,intra,extra\n")
    for ts in u.trajectory:
        fh.write(f"{ts.frame},{contacts(ia, ib):.4f},{contacts(ea, eb):.4f}\n")
print(f"wrote {out}")
