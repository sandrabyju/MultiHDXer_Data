# NCX_Mj reweighting: evaluation of the AlphaFold3/AFsample3 and enhanced-MD ensembles

## Input (`inputs/`)

- `hdx_{wt,5l6}_na_15s.dat` — HDX-MS deuterium fractions at 15 s (0.25 min), WT and 5L6-8, with Na+
- `rmsd_prod_all.csv` — one row per AlphaFold3/AFsample3 model (100,050; MSA random fractions 0.4, 0.5, 0.6) in the order used everywhere below (f40, f50, f60); column `path` gives the model file (as `../NCX_alphafold3/AFsample/models_prod/...`)
- `af_models_to_traj/` — how the models were turned into one trajectory (`all_prod.dcd`, 100,050 frames) and topology (`ref_f40.gro`): `rmsd_to_reference.tcl` (model list and order), `cif2pdb.tcl`, `pdb2gmx.slurm` (amber99sb-ildn, `answers.txt`), `gmxtoxtc.slurm`, `xtc2dcd.tcl`, `combine.slurm`, `check_dcd.tcl`. The scripts are as run, with the cluster paths
- `ncx_contacts.py` — intracellular and extracellular Cα–Cα contacts of each model (`contacts_prod.csv`; `af_models_to_traj/ncx_contacts.slurm`)
- `setup_grid_ensemble.py` — grid ensemble in `grid_bw0p5/`: models binned on (intracellular, extracellular) contacts, bin width 0.5; every occupied cell (91) is one frame with the mean contacts/H-bonds of its models; definition (`grid_definition.dat`), intrinsic rates
- `make_eq_OF_IF_weights.py` — initial weights of the grid cells, OF and IF equally weighted (`grid_bw0p5/grid_initial_weights_eqOFIF.dat`; OF if intracellular > extracellular contacts at the cell centre)
- `calc_hdx_combined.tar.gz` — per-residue HDX contacts and H-bonds (`Contacts_chain_0_res_*.tmp`, `Hbonds_chain_0_res_*.tmp`) and intrinsic rates; unpacks to `calc_hdx_combined/`
  - `af/` — 81 residues, 100,050 models (order of `rmsd_prod_all.csv`), `f40_Intrinsic_rates.dat`
  - `md/` — 287 residues, 39,395 enhanced-MD frames, `Intrinsic_rates_4C.dat`
- `calc_hdx/` — how `calc_hdx_combined/af` was made: HDXer `calc_hdx.py` (Best–Vendruscolo model, 4 °C) run on the f40, f50, f60 trajectories (`run.slurm`, segments `NCX_segs.txt`, topology `ref_f40_hdx.gro`, Slurm logs `calchdx_ncx_*.out`, calc_hdx logs `f{40,50,60}_calc_hdx.log`), then joined in that order (`concatenate.sh`). The scripts are as run, with the cluster paths
- `md_initweights.dat` — initial weights of the MD frames (OF and IF equally weighted; frames in neither state have weight 0)
- AlphaFold3/AFsample3 models, `all_prod.dcd` and the MD trajectory — not included

## Run

1. Make the derived inputs (from `inputs/`):

       tar xzf calc_hdx_combined.tar.gz
       CONTACTS_DIR=calc_hdx_combined python setup_grid_ensemble.py
       python make_eq_OF_IF_weights.py

   `contacts_prod.csv` needs `all_prod.dcd`, made from the models with the scripts in `af_models_to_traj/` (MDAnalysis, VMD, GROMACS).

2. Reweight (`reweighting/`; multi-ensemble, WT and 5L6-8 together, same γ for both; 15 s data; MC sampling of the HDX model parameters; prior scale 5). Install multiHDXer (released separately) in a conda env named `MULTIHDXER_ENV`, then:

       bash reweighting/submit_all.bash

   | Run directory | Ensemble | γ |
   |---|---|---|
   | `af_multiensemble_gamma{γ}` | AF models, grid cells of `grid_bw0p5` | 2–5000 |
   | `md_multiensemble_gamma{γ}` | Enhanced-MD frames | 0.001–2000 |

3. Plot: run `plotting/plot_figures.ipynb` from `plotting/`.

## Output

- `reweighting/*/reweight_*_gamma*/` — reweighting results, plus the Slurm log. The deposited results were made with the same settings in HDXer (`reweighting_backexchange_N`); the deposited files are numbered `_0` (WT) and `_1` (5L6-8), multiHDXer numbers them `_1` and `_2`. The `KeyError: 'lambda_mod'` at the end of the MD Slurm logs comes from the summary printout after the results were written
- `figures/NCXMj_ensemble_evaluation.{pdf,png}` — MSE (WT + 5L6-8) vs total apparent work (WT + 5L6-8), AF and MD ensembles

Hard-coded in `plot_figures.ipynb`: the axis range (x up to 9.3 kJ/mol; AF γ = 5000, at 14.5 kJ/mol, is outside).
