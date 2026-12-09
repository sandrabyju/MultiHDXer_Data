# TeaA reweighting: effect of peptide-segment length

## Input (`inputs/`)

- `exp_artificial_{60_closed_40_open,40_closed_60_open}.dat` — per-residue deuterium fractions, loss-free
- `exp_artificial_{60_closed_40_open,40_closed_60_open}_scaled.dat` — per-residue deuterium fractions with simulated deuterium loss
- `run_seg.py` — averages the per-residue data over nonoverlapping segments of 5, 10, 15, 20, and 50 residues (`segments/`)
- `state_verification_TeaA_initial_reimaged_rmsd.dat` — RMSD of each frame of the initial ensemble from the closed and open reference structures
- `calc_hdx/calc_hdx_combined.tar.gz` — per-frame contacts and H-bonds of the initial ensemble (`Contacts_chain_0_res_*.tmp`, `Hbonds_chain_0_res_*.tmp`) and intrinsic rates (`TeaA_all_Intrinsic_rates.dat`)
- `calc_hdx/{run.slurm,calc_hdx.py,TeaA_ref_closed_state.pdb,TeaA_byresidue_segments.dat,TeaA_all_HDX_analysis.log}` — calc_hdx run that made them from the initial-ensemble trajectory `TeaA_initial_reimaged.xtc` (deposited separately on Zenodo)

## Run

1. Make the segment data:

       python3 inputs/run_seg.py

2. Reweight (`reweighting/`, γ = 100). Install multiHDXer (released separately) in a conda env named `MULTIHDXER_ENV`, then:

       tar -xzf inputs/calc_hdx/calc_hdx_combined.tar.gz -C inputs/calc_hdx
       bash reweighting/submit_all.bash

   | Run directory | Method | Data |
   |---|---|---|
   | `multiensemble_Dloss_seg{N}` | Multi-ensemble, both mixtures together (`run_multiensemble.py`) | Deuterium loss |
   | `HDXer_lossfree_{60open_40closed,40open_60closed}_seg{N}` | Conventional HDXer, one mixture (`run_hdxer.py`) | Loss-free |

3. Plot: run `plotting/plot_figures.ipynb` from `plotting/`.

## Output

- `reweighting/*/reweight_*_gamma100.0/` — reweighting results, plus the Slurm log. In the deposited multi-ensemble results, `final_weights.dat` is 40% open / 60% closed and `final_weights2.dat` is 60% open / 40% closed; multiHDXer names them `final_weights_1.dat` and `final_weights_2.dat`.
- `figures/delta_rmsd_vary_seg_A_multiens_60open_40closed.{pdf,png}` — (A) multi-ensemble, 60% open / 40% closed
- `figures/delta_rmsd_vary_seg_B_multiens_40open_60closed.{pdf,png}` — (B) multi-ensemble, 40% open / 60% closed
- `figures/delta_rmsd_vary_seg_C_HDXer_60open_40closed.{pdf,png}` — (C) conventional HDXer, 60% open / 40% closed
- `figures/delta_rmsd_vary_seg_D_HDXer_40open_60closed.{pdf,png}` — (D) conventional HDXer, 40% open / 60% closed
