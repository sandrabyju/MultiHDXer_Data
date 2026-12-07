# TeaA states: pairwise deuteration differences

## Input (`inputs/`)

- `exp_artificial_100_{open,intermediate,closed}_scaled.dat` — per-residue deuterium fractions of each state with simulated deuterium loss (columns: residue − 1, residue, D at 0.167, 1, 10, 60, 120 min)

## Run

Run `plotting/plot_figure.ipynb` from `plotting/`.

## Output

- `figures/TeaA_states_pairwise_deltaD_heatmap.{pdf,png}` — ΔD per residue and labeling time: (A) open − intermediate, (B) open − closed, (C) closed − intermediate
