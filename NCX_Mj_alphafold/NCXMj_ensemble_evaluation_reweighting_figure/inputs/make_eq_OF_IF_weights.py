#!/usr/bin/env python3
"""
Initial grid weights with equal total population for OF and IF.

A grid cell is OF if intra_center > extra_center (extracellular side open,
intracellular side closed) and IF otherwise. Within each state the cells keep
their relative grid populations; each state is then scaled to half of the
total. Weights sum to the number of grids, as in grid_initial_weights.dat.

    python make_eq_OF_IF_weights.py
"""
import os
import numpy as np
import pandas as pd

GRID_DIR = os.environ.get("GRID_DIR", "grid_bw0p5")
OUT = f"{GRID_DIR}/grid_initial_weights_eqOFIF.dat"

g = pd.read_csv(f"{GRID_DIR}/grid_definition.dat", sep=r"\s+")
pop = g["population"].to_numpy(dtype=float)
is_of = (g["intra_center"] > g["extra_center"]).to_numpy()
if (g["intra_center"] == g["extra_center"]).any():
    raise SystemExit("some grid centres lie on intra == extra; cannot assign OF/IF")

w = np.empty_like(pop)
for state in (is_of, ~is_of):
    w[state] = 0.5 * pop[state] / pop[state].sum()
w *= len(g)

np.savetxt(OUT, w, fmt="%.10f")
for name, s in (("OF", is_of), ("IF", ~is_of)):
    print(f"{name}: {s.sum()} grids, {int(pop[s].sum())} models, "
          f"original share {pop[s].sum() / pop.sum():.4f}, new share {w[s].sum() / w.sum():.4f}")
print(f"wrote {OUT} ({len(w)} grids, sum={w.sum():.4f})")
