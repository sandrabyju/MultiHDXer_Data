# NCX_Mj reweighting: alternating access from AlphaFold3/AFsample3 models and enhanced MD

## Input (`inputs/`)

- `hdx_{wt,5l6}_na_15s.dat` — HDX-MS deuterium fractions at 15 s (0.25 min), WT and 5L6-8, with Na+
- `rmsd_prod_all.csv` — one row per AlphaFold3/AFsample3 model (100,050; MSA random fractions 0.4, 0.5, 0.6) in the order used everywhere below (f40, f50, f60); column `path` gives the model file (as `../NCX_alphafold3/AFsample/models_prod/...`)
- `af_models_to_traj/` — how the models were turned into one trajectory (`all_prod.dcd`, 100,050 frames) and topology (`ref_f40.gro`): `rmsd_to_reference.tcl` (model list and order), `cif2pdb.tcl`, `pdb2gmx.slurm` (amber99sb-ildn, `answers.txt`), `gmxtoxtc.slurm`, `xtc2dcd.tcl`, `combine.slurm`, `check_dcd.tcl`. The scripts are as run, with the cluster paths
- `ncx_contacts.py` — intracellular and extracellular Cα–Cα contacts of each model (`contacts_prod.csv`; `af_models_to_traj/ncx_contacts.slurm`)
- `setup_grid_ensemble.py` — grid ensemble in `grid_bw0p5/`: models binned on (intracellular, extracellular) contacts, bin width 0.5; every occupied cell is one frame with the mean contacts/H-bonds of its models
- `make_split3.py` — cells with ≥ 6 models, in `split3/`: `set0` = all models of each cell, `set1`–`set3` = every third model of each cell (standard error). Per cell: mean contacts/H-bonds, initial weight (OF and IF equally weighted, `grid_initial_weights_eqOFIF.dat`), definition (`grid_definition.dat`); intrinsic rates
- `calc_hdx_combined.tar.gz` — per-residue HDX contacts and H-bonds (`Contacts_chain_0_res_*.tmp`, `Hbonds_chain_0_res_*.tmp`) and intrinsic rates; unpacks to `calc_hdx_combined/`
  - `af/` — 81 residues, 100,050 models (order of `rmsd_prod_all.csv`), `f40_Intrinsic_rates.dat`
  - `md/` — 287 residues, 39,395 enhanced-MD frames, `Intrinsic_rates_4C.dat`
- `calc_hdx/` — how `calc_hdx_combined/af` was made: HDXer `calc_hdx.py` (Best–Vendruscolo model, 4 °C) run on the f40, f50, f60 trajectories (`run.slurm`, segments `NCX_segs.txt`, topology `ref_f40_hdx.gro`, Slurm logs `calchdx_ncx_*.out`, calc_hdx logs `f{40,50,60}_calc_hdx.log`), then joined in that order (`concatenate.sh`). The scripts are as run, with the cluster paths
- `md_eff_points_filt.out` — CV1 (column 2) and CV2 (column 3) of each MD frame
- `md_initweights.dat` — initial weights of the MD frames (OF and IF equally weighted; frames in neither state have weight 0)
- AlphaFold3/AFsample3 models, `all_prod.dcd` and the MD trajectory — not included

## Run

1. Make the derived inputs (from `inputs/`):

       tar xzf calc_hdx_combined.tar.gz
       CONTACTS_DIR=calc_hdx_combined python setup_grid_ensemble.py
       CONTACTS_DIR=calc_hdx_combined python make_split3.py

   `contacts_prod.csv` needs `all_prod.dcd`, made from the models with the scripts in `af_models_to_traj/` (MDAnalysis, VMD, GROMACS).

2. Reweight (`reweighting/`; multi-ensemble, WT and 5L6-8 together; 15 s data; MC sampling of the HDX model parameters; prior scale 1). Install multiHDXer (released separately) in a conda env named `MULTIHDXER_ENV`, then:

       bash reweighting/submit_all.bash

   | Run directory | Ensemble | γ |
   |---|---|---|
   | `af_multiensemble_set{0-3}_gamma200` | AF models, grid cells of `split3/set{0-3}` | 200, scaled 5 (WT) and 1 (5L6-8) |
   | `md_multiensemble_gamma400` | Enhanced-MD frames | 400 |

3. Plot: run `plotting/plot_figures.ipynb` from `plotting/`.

## Output

- `reweighting/*/reweight_*_gamma*/` — reweighting results, plus the Slurm log. The deposited results were made with the same settings in HDXer: AF with `reweighting_backexchange_N` (files numbered `_0` WT, `_1` 5L6-8), MD with `reweighting_backexchange` (unnumbered WT, `2` 5L6-8). multiHDXer numbers them `_1` and `_2`
- `figures/NCXMj_alternating_access_B.{pdf,png}` — (B) OF and IF populations of the AF models: initial, and reweighted with WT and 5L6-8 data (set0; error = standard error over set1–set3)
- `figures/NCXMj_alternating_access_C.{pdf,png}` — (C) OF and IF populations of the enhanced-MD frames: initial, and reweighted with WT and 5L6-8 data

Hard-coded in `plot_figures.ipynb`: OF/IF of a grid cell (OF if intracellular > extracellular contacts at the cell centre), and the MD states (OF: CV1 ≤ 1.3 and CV2 ≤ 1.55; IF: CV1 > 1.45 and CV2 > 1.7).
