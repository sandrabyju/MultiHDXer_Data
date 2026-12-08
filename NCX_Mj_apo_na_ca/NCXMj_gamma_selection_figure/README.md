# NCX_Mj reweighting: selection of reweighting strengths

## Input (`inputs/`)

- `NCX_HDX.xlsx`, `convert_ncx_hdx.py` — HDX-MS data (apo, Na⁺, Ca²⁺; 15, 120, 1200 s); converts them to deuterium fractions, not corrected for deuterium loss (`WT_{apo,Na,Ca}_fracD.dat`)
- `make_t1_data.bash` — keeps 15 s (`WT_*_fracD_t1.dat`)
- `colvar/{3na,2na,apo,ca}/COLVAR_*_7.dat`, `make_cv_timeseries.bash` — extracellular (column 2) and intracellular (column 3) contacts of each MD frame (`contacts_combined_na_apo_ca.dat`; frames ordered 3 Na⁺, 2 Na⁺, apo, Ca²⁺)
- `bin_calc_hdx.py` — 50 × 50 grid of extracellular vs intracellular contacts (`grid_nbins50/`, 1400 populated bins): per bin mean contacts/H-bonds, frame count, intrinsic rates
- `gen_equal_pop_bin_weights.py` — initial weights giving open (< 9 contacts), semi-occluded and occluded (> 15 contacts) states 1/3 each (`grid_nbins50/eqpop_bin_weights_3ens.dat`)
- `make_split3_binned.py` — bins with ≥ 6 frames, 1000 bins (`split3/set0`, used here; `set1`–`set3` are also made by the script but not used), with the same equal-population initial weights
- `calc_hdx_combined.tar.gz` — per-frame contacts/H-bonds of each residue (88,596 frames: 3 Na⁺, 2 Na⁺, apo, Ca²⁺) and intrinsic rates, from HDXer `calc_hdx.py`
- `calc_hdx/` — calc_hdx runs (one per system, with logs) and merging script that made `calc_hdx_combined/`; MD trajectories are not included

## Run

1. Make the derived inputs (from `inputs/`):

       tar xzf calc_hdx_combined.tar.gz
       python convert_ncx_hdx.py
       bash make_t1_data.bash
       bash make_cv_timeseries.bash
       python bin_calc_hdx.py --contacts contacts_combined_na_apo_ca.dat --col_oc 1 --col_ic 2 \
           --datadir calc_hdx_combined --outdir grid_nbins50 --nbins 50
       python gen_equal_pop_bin_weights.py --bin_info grid_nbins50/bin_info.npz --low 9 --high 15 \
           --outfile grid_nbins50/eqpop_bin_weights_3ens.dat
       CONTACTS_DIR=calc_hdx_combined python make_split3_binned.py

2. Reweight (`reweighting/`; 15 s data; MC sampling of the HDX model parameters). Install multiHDXer (released separately) in a conda env named `MULTIHDXER_ENV`, then:

       bash reweighting/submit_all.bash

   | Run directory | Method | Panel |
   |---|---|---|
   | `multiensemble_set0_gamma{γ}` | Multi-ensemble, Na⁺, apo and Ca²⁺ together, one γ for all (`run_multiensemble.py`, prior scale 5); γ = 10–1000 | A–C |
   | `multiensemble_set0_gamma200_gs3-1-1.75` | As above, γ = 200 scaled by 3, 1, 1.75 (γ = 600, 200, 350 for Na⁺, apo, Ca²⁺) | D, after |
   | `no_reweighting_{apo,ca,na}` | No reweighting, one dataset, initial weights of the 1400-bin grid (`run_no_reweighting.py`) | D, before |

3. Plot: run `plotting/plot_figures.ipynb` from `plotting/`.

## Output

- `reweighting/*/` — reweighting results, plus the Slurm log. `*_work_*.dat` (last row: γ, MSE, RMSE, apparent work in kJ/mol) are used for A–C. The deposited results were made with the same settings in HDXer (`reweighting_backexchange_N`); the deposited multi-ensemble files are numbered `_0` (Na⁺), `_1` (apo) and `_2` (Ca²⁺), multiHDXer numbers them `_1`, `_2` and `_3`. The deposited no-reweighting logs list prior scale 5, which has no effect for one dataset.
- `figures/NCXMj_gamma_selection_{A_apo,B_na,C_ca}.{pdf,png}` — (A–C) N_eff = N exp(−W/k_BT) (N = 1000 bins, kT = 2.304 kJ/mol) vs γ for apo, Na⁺ and Ca²⁺, selected γ marked
- `figures/NCXMj_gamma_selection_D.{pdf,png}` — (D) predicted vs experimental deuterium uptake (%), all peptides of Na⁺, apo and Ca²⁺: before (black) and after (red) reweighting, after values divided by the deuterium-loss factor (`*_scale_fact.dat`); band ±8 percentage points around y = x
