# LeuT reweighting: individual vs multi-ensemble reweighting of alternating access

## Input (`inputs/`)

- `LeuT_{WT,Y268A}_expt_commonsegs.dat` — HDX-MS deuterium fractions (0.167, 1, 10, 120 min), deuterium-loss corrected
- `for_TD_correction{,_YA}.csv`, `make_uncorr_from_corrected.py` — raw DynamX uptake (WT, Y268A); converts the corrected data to uncorrected data (`LeuT_{WT,Y268A}_expt_commonsegs_uncorr.dat`)
- `make_t1t2_data.bash` — keeps 0.167 and 1 min (`*_t1t2.dat`)
- `3TT1_protein_chainA.pdb`, `3TT3_protein_chainA.pdb`, `check_contacts_correct.py` — OF and IF X-ray structures; intracellular and extracellular Cα–Cα switching pairs (`contact_switch.csv`)
- `coordination_traj.py` — intracellular and extracellular contacts of each MD frame (`cv_timeseries.dat`)
- `build_cell_sets.py` — grid ensemble (bin width 0.2, cells with ≥ 6 frames) in `grid_bw0p2_min6/`: `set0` = all frames of each cell, `set1`–`set3` = every third frame of each cell (standard error). Per cell: mean contacts/H-bonds, initial weight (OF and IF equally weighted), definition (`grid_definition.dat`); intrinsic rates
- `calc_hdx_combined.tar.gz` — per-residue HDX contacts and H-bonds of every MD frame (`Contacts_chain_0_res_*.tmp`, `Hbonds_chain_0_res_*.tmp`; 82 residues, 120,000 frames: WT then Y268A) and intrinsic rates (`LeuT_{WT,Y268A}_Intrinsic_rates.dat`); unpacks to `calc_hdx_combined/`
- `calc_hdx/` — how `calc_hdx_combined` was made: HDXer `calc_hdx.py` (Best–Vendruscolo model) run on the WT and Y268A trajectories (`run.slurm`, segments `LeuT_common_segs.txt`, Slurm logs `calchdx_LeuT_*.out`, calc_hdx logs `{WT,Y268A}_calc_hdx.log`), then WT and Y268A frames concatenated (`concatenate_combined.slurm`). The scripts are as run, with the cluster paths
- MD trajectories — deposited separately on Zenodo

## Run

1. Make the derived inputs (from `inputs/`; MDAnalysis needed for steps 3–4):

       python make_uncorr_from_corrected.py
       bash make_t1t2_data.bash
       python check_contacts_correct.py
       TRAJ_DIR=<trajectories> python coordination_traj.py
       tar -xzf calc_hdx_combined.tar.gz
       CONTACTS_DIR=calc_hdx_combined FORCE=1 python build_cell_sets.py

2. Reweight (`reweighting/`; 0.167 and 1 min data; MC sampling of the HDX model parameters; γ = 0.5–50; sets 0–3). Install multiHDXer (released separately) in a conda env named `MULTIHDXER_ENV`, then:

       bash reweighting/submit_all.bash

   | Run directory | Method | Data |
   |---|---|---|
   | `individual_{WT,Y268A}_set{0-3}_gamma{γ}` | Individual reweighting (`run_hdxer.py`) | Deuterium-loss corrected |
   | `multiensemble_set{0-3}_gamma{γ}` | Multi-ensemble, WT and Y268A together (`run_multiensemble.py`, prior scale 50) | Uncorrected |

3. Plot: run `plotting/plot_figures.ipynb` from `plotting/`.

## Output

- `reweighting/*/reweight_*_gamma*/` — reweighting results, plus the Slurm log. The deposited results were made with the same settings in HDXer (`reweighting_backexchange_N`); the deposited multi-ensemble files are numbered `_0` (WT) and `_1` (Y268A), multiHDXer numbers them `_1` and `_2`.
- `figures/LeuT_alternating_access_D_individual_Dloss_corrected.{pdf,png}` — (D) ΔPopulation (IF − OF) vs γ, individual reweighting
- `figures/LeuT_alternating_access_E_multiensemble_uncorrected.{pdf,png}` — (E) ΔPopulation (IF − OF) vs γ, multi-ensemble reweighting
- `figures/LeuT_alternating_access_F_{initial,WT,Y268A}.{pdf,png}` — (F) −ln(population) vs extracellular and intracellular contacts: initial ensemble, and multi-ensemble reweighting (γ = 40) with WT and Y268A data
