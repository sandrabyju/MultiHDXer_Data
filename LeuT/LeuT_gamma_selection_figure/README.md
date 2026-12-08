# LeuT reweighting: selection of reweighting strength

## Input (`inputs/`)

- `LeuT_{WT,Y268A}_expt_commonsegs.dat` — HDX-MS deuterium fractions (0.167, 1, 10, 120 min), deuterium-loss corrected
- `for_TD_correction{,_YA}.csv`, `make_uncorr_from_corrected.py` — raw DynamX uptake (WT, Y268A); converts the corrected data to uncorrected data (`LeuT_{WT,Y268A}_expt_commonsegs_uncorr.dat`)
- `make_t1t2_data.bash` — keeps 0.167 and 1 min (`*_t1t2.dat`)
- `3TT1_protein_chainA.pdb`, `3TT3_protein_chainA.pdb`, `check_contacts_correct.py` — OF and IF X-ray structures; intracellular and extracellular Cα–Cα switching pairs (`contact_switch.csv`)
- `coordination_traj.py` — intracellular and extracellular contacts of each MD frame (`cv_timeseries.dat`)
- `build_cell_sets.py` — grid ensemble (bin width 0.2, cells with ≥ 6 frames) in `grid_bw0p2_min6/`: `set0` = all frames of each cell (used here; `set1`–`set3` are also made by the script but not used). Per cell: mean contacts/H-bonds, initial weight (OF and IF equally weighted), definition (`grid_definition.dat`); intrinsic rates
- MD trajectories, per-frame contacts/H-bonds and intrinsic rates — deposited separately on Zenodo

## Run

1. Make the derived inputs (from `inputs/`; MDAnalysis needed for steps 3–4):

       python make_uncorr_from_corrected.py
       bash make_t1t2_data.bash
       python check_contacts_correct.py
       TRAJ_DIR=<trajectories> python coordination_traj.py
       CONTACTS_DIR=<per-frame contacts/H-bonds> FORCE=1 python build_cell_sets.py

2. Reweight (`reweighting/`; multi-ensemble, WT and Y268A together, `run_multiensemble.py`; uncorrected 0.167 and 1 min data; MC sampling of the HDX model parameters; prior scale 50; set0; γ = 1–100). Install multiHDXer (released separately) in a conda env named `MULTIHDXER_ENV`, then:

       bash reweighting/submit_all.bash

   Run directories: `multiensemble_set0_gamma{γ}`.

3. Plot: run `plotting/plot_figures.ipynb` from `plotting/`.

## Output

- `reweighting/*/reweight_*_gamma*/` — reweighting results, plus the Slurm log. `*_work_{0,1}.dat` (last row: γ, MSE, RMSE, apparent work in kJ/mol) are used for the figure. The deposited results were made with the same settings in HDXer (`reweighting_backexchange_N`); the deposited files are numbered `_0` (WT) and `_1` (Y268A), multiHDXer numbers them `_1` and `_2`.
- `figures/LeuT_gamma_selection_A.{pdf,png}` — (A) total MSE (WT + Y268A) vs total apparent work, γ = 40 marked
- `figures/LeuT_gamma_selection_B.{pdf,png}` — (B) N_eff/N = ½ Σ_i exp(−W_i/k_BT) (i = WT, Y268A; kT = 2.494 kJ/mol) vs γ, γ = 40 marked
