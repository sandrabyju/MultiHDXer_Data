# TeaA reweighting: ΔRMSD distributions and deuterium-loss correction (10-residue peptides)

## Input (`inputs/`)

- `exp_artificial_100_{open,intermediate,closed}_10.dat` — true deuterium fractions
- `exp_artificial_100_{open,intermediate,closed}_scaled_10.dat` — simulated deuterium-loss data
- `run_seg_3.py` — averages the per-residue synthetic data into 10-residue peptides
- `state_verification_TeaA_initial_reimaged_rmsd.dat` — RMSD of each frame of the initial ensemble from the closed and open reference structures
- `calc_hdx/calc_hdx_combined.tar.gz` — per-frame contacts and H-bonds of the initial ensemble (`Contacts_chain_0_res_*.tmp`, `Hbonds_chain_0_res_*.tmp`) and intrinsic rates (`TeaA_all_Intrinsic_rates.dat`)
- `calc_hdx/{run.slurm,calc_hdx.py,TeaA_ref_closed_state.pdb,TeaA_byresidue_segments.dat,TeaA_all_HDX_analysis.log}` — calc_hdx run that made them from the initial-ensemble trajectory `TeaA_initial_reimaged.xtc` (deposited separately on Zenodo)

## Run

1. Make the 10-residue peptide data:

       python3 inputs/run_seg_3.py

2. Reweight (`reweighting/`). Install multiHDXer (released separately) in a conda env named `MULTIHDXER_ENV`, then submit each run with Slurm:

       tar -xzf inputs/calc_hdx/calc_hdx_combined.tar.gz -C inputs/calc_hdx
       cd reweighting/<run directory> && bash submit.bash

   | Run directory | Method | Data | γ used |
   |---|---|---|---|
   | `reweight_artificial_{state}_noBE_scale_allframes_seg10` | Individual-ensemble (traditional HDXer) | Deuterium loss | 10 |
   | `reweight_artificial_{state}_noBE_noscale_allframes_seg10` | Individual-ensemble (traditional HDXer) | True fractions | 100 |
   | `reweight_artificial_BE_scaled_allframes_100_100_100_mcmin_seg10` | Multi-ensemble (all three states together) | Deuterium loss | 100 |

3. Plot (`plotting/plot_figures.ipynb`, run from `plotting/`):
   - Cell 1: ΔRMSD distributions
   - Cell 2: corrected vs. true deuterium fractions

## Output

- `reweighting/*/reweight_*_gamma*/` — reweighting results for the γ used, plus the Slurm log. The deposited multi-ensemble files are numbered 0–2 (closed, open, intermediate); multiHDXer numbers them 1–3.
- `figures/delta_rmsd_trad_Dloss_100_{open,intermediate,closed}_seg10.{pdf,png}` — initial vs. individual-ensemble reweighting with deuterium loss
- `figures/delta_rmsd_trueD_vs_multiens_100_{open,intermediate,closed}_seg10.{pdf,png}` — initial vs. individual-ensemble reweighting with true fractions and multi-ensemble reweighting with deuterium loss
- `figures/fig2_row4_corr_{open,intermediate,closed}_with_baseline_seg10.{pdf,png}` — deuterium-loss correction
