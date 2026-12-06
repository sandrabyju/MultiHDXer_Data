# TeaA reweighting: effect of reduced peptide coverage (10-residue peptides)

## Input (`inputs/`)

- `exp_artificial_{60_closed_40_open,40_closed_60_open}_10.dat` — 10-residue peptide deuterium fractions, loss-free
- `exp_artificial_{60_closed_40_open,40_closed_60_open}_scaled_10.dat` — 10-residue peptide deuterium fractions with simulated deuterium loss
- `remove_segments.py` — ranks peptides by the mean absolute difference in deuterated fraction between the two datasets and removes the top 10–70% (`removed/`). The deuterium-loss data (multi-ensemble) are ranked on the scaled data; the loss-free data (conventional HDXer) are ranked on the loss-free data.
- `state_verification_TeaA_initial_reimaged_rmsd.dat` — RMSD of each frame of the initial ensemble from the closed and open reference structures
- Contacts/H-bonds of the initial ensemble (`Contacts_chain_0_res_*.tmp`, `Hbonds_chain_0_res_*.tmp`) and intrinsic rates (`TeaA_all_Intrinsic_rates.dat`) — deposited separately on Zenodo

## Run

1. Remove peptides:

       python3 inputs/remove_segments.py

2. Reweight (`reweighting/`, γ = 100). Install multiHDXer (released separately) in a conda env named `MULTIHDXER_ENV`. Set `trajfolders` and `ratefile` in each `run.slurm` to your copies of the files, then:

       bash reweighting/submit_all.bash

   | Run directory | Method | Data |
   |---|---|---|
   | `multiensemble_Dloss_remove{pct}` | Multi-ensemble, both mixtures together (`run_multiensemble.py`) | Deuterium loss |
   | `HDXer_lossfree_{60open_40closed,40open_60closed}_remove{pct}` | Conventional HDXer, one mixture (`run_hdxer.py`) | Loss-free |

   `remove0` uses all peptides.

3. Plot: run `plotting/plot_figures.ipynb` from `plotting/`.

## Output

- `reweighting/*/reweight_*_gamma100.0/` — reweighting results, plus the Slurm log. In the deposited multi-ensemble results, `final_weights.dat` is 40% open / 60% closed and `final_weights2.dat` is 60% open / 40% closed; multiHDXer names them `final_weights_1.dat` and `final_weights_2.dat`.
- `figures/delta_rmsd_remove_seg10_A_multiens_60open_40closed.{pdf,png}` — multi-ensemble, 60% open / 40% closed
- `figures/delta_rmsd_remove_seg10_B_multiens_40open_60closed.{pdf,png}` — multi-ensemble, 40% open / 60% closed
- `figures/delta_rmsd_remove_seg10_C_HDXer_60open_40closed.{pdf,png}` — conventional HDXer, 60% open / 40% closed
- `figures/delta_rmsd_remove_seg10_D_HDXer_40open_60closed.{pdf,png}` — conventional HDXer, 40% open / 60% closed
