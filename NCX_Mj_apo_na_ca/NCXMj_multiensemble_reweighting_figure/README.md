# NCX_Mj multi-ensemble reweighting: ion-dependent extracellular vestibule closure

## Input (`inputs/`)

- `NCX_HDX.xlsx`, `convert_ncx_hdx.py` — HDX-MS data (apo, Na⁺, Ca²⁺; 15, 120, 1200 s); converts them to deuterium fractions, not corrected for deuterium loss (`WT_{apo,Na,Ca}_fracD.dat`)
- `make_t1_data.bash` — keeps 15 s (`WT_*_fracD_t1.dat`)
- `make_deltaD_t1.bash` — deuterium-uptake difference at 15 s, Ca²⁺ − apo and Na⁺ − apo, per peptide (`WT_deltaD_t1.dat`; panel A colours)
- `colvar/{3na,2na,apo,ca}/COLVAR_*_7.dat`, `make_cv_timeseries.bash` — extracellular (column 2) and intracellular (column 3) contacts of each MD frame (`contacts_combined_na_apo_ca.dat`; frames ordered 3 Na⁺, 2 Na⁺, apo, Ca²⁺)
- `bin_calc_hdx.py` — 50 × 50 grid of extracellular vs intracellular contacts; per bin mean contacts/H-bonds, initial weight, intrinsic rates (`grid_nbins50/`)
- `make_split3_binned.py` — bins with ≥ 6 frames in `split3/`: `set0` = all frames of each bin, `set1`–`set3` = every third frame of each bin (standard error). Initial weights give open (< 9 contacts), semi-occluded and occluded (> 15 contacts) states 1/3 each (`eqpop_bin_weights_3ens.dat`)
- `xray/5HXR_ca*.pdb`, `xray/5HXE_high_Na*.pdb` — Ca²⁺- and Na⁺-bound X-ray structures. Their extracellular contacts (14.55, 17.91) are hard-coded in the plotting notebook
- `calc_hdx_combined.tar.gz` — per-frame contacts/H-bonds of each residue (88,596 frames: 3 Na⁺, 2 Na⁺, apo, Ca²⁺) and intrinsic rates, from HDXer `calc_hdx.py`
- `calc_hdx/` — calc_hdx runs (one per system, with logs) and merging script that made `calc_hdx_combined/`; MD trajectories are not included

## Run

1. Make the derived inputs (from `inputs/`):

       tar xzf calc_hdx_combined.tar.gz
       python convert_ncx_hdx.py
       bash make_t1_data.bash
       bash make_deltaD_t1.bash
       bash make_cv_timeseries.bash
       python bin_calc_hdx.py --contacts contacts_combined_na_apo_ca.dat --col_oc 1 --col_ic 2 \
           --datadir calc_hdx_combined --outdir grid_nbins50 --nbins 50
       CONTACTS_DIR=calc_hdx_combined python make_split3_binned.py

2. Reweight (`reweighting/`; 15 s data of Na⁺, apo and Ca²⁺ together; γ = 200 scaled by 3, 1, 1.75, i.e. γ = 600, 200, 350; prior scale 5; MC sampling of the HDX model parameters; sets 0–3). Install multiHDXer (released separately) in a conda env named `MULTIHDXER_ENV`, then:

       bash reweighting/submit_all.bash

   | Run directory | Method | Data |
   |---|---|---|
   | `multiensemble_set{0-3}_gamma200` | Multi-ensemble, Na⁺, apo and Ca²⁺ together (`run_multiensemble.py`) | Uncorrected |

3. Plot: run `plotting/plot_figures.ipynb` from `plotting/`.

## Output

- `reweighting/*/reweight_*_gamma200_gs3-1-1.75/` — reweighting results, plus the Slurm log. The deposited results were made with the same settings in HDXer (`reweighting_backexchange_N`); the deposited files are numbered `_0` (Na⁺), `_1` (apo) and `_2` (Ca²⁺), multiHDXer numbers them `_1`, `_2` and `_3`.
- `figures/NCXMj_multiensemble_C_{apo,ca,na}.{pdf,png}` — (C) population vs extracellular contacts: initial ensemble (apo panel) and reweighted ensemble (mean ± standard error of sets 1–3), with the X-ray structures (Ca²⁺, Na⁺ panels)
