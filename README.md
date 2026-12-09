# MultiHDXer_Data

Inputs, reweighting runs, plotting notebooks and figures for the multiHDXer study. Each folder below is one figure, with its own `README.md` (Input / Run / Output).

## Contents

| System | Folder | Figure |
|---|---|---|
| TeaA (synthetic data) | `TeaA/TeaA_reweighting_distributions_Dloss_correction_figure` | ΔRMSD distributions and deuterium-loss correction |
| | `TeaA/TeaA_peptide_coverage_reweighting_figure` | Effect of reduced peptide coverage |
| | `TeaA/TeaA_segment_length_reweighting_figure` | Effect of peptide-segment length |
| | `TeaA/TeaA_noise_reweighting_figure` | Effect of HDX-MS data uncertainty |
| | `TeaA/TeaA_states_pairwise_deltaD_figure` | Pairwise deuteration differences of the states |
| | `TeaA/TeaA_states_deltaD_vs_intermediate_figure` | Deuteration difference relative to the intermediate (structure rendering) |
| LeuT | `LeuT/LeuT_alternating_access_reweighting_figure` | Individual vs multi-ensemble reweighting of alternating access |
| | `LeuT/LeuT_labeling_time_reweighting_figure` | Effect of labeling-time selection |
| | `LeuT/LeuT_gamma_selection_figure` | Selection of the reweighting strength |
| NCX_Mj, apo / Na⁺ / Ca²⁺ | `NCX_Mj_apo_na_ca/NCXMj_multiensemble_reweighting_figure` | Ion-dependent extracellular vestibule closure |
| | `NCX_Mj_apo_na_ca/NCXMj_gamma_selection_figure` | Selection of the reweighting strengths |
| NCX_Mj, WT / 5L6-8 | `NCX_Mj_alphafold/NCXMj_alternating_access_reweighting_figure` | Alternating access from AlphaFold3/AFsample3 models and enhanced MD |
| | `NCX_Mj_alphafold/NCXMj_ensemble_evaluation_reweighting_figure` | Evaluation of the AlphaFold3/AFsample3 and MD ensembles |

## Folder layout

Each reweighting folder has:

- `inputs/` — HDX-MS data, per-frame HDX contacts/H-bonds (`calc_hdx_combined.tar.gz`), intrinsic rates, initial weights, and the scripts that make the derived inputs
- `reweighting/` — one directory per run (`run.slurm`, results, Slurm log), shared run script, `submit_all.bash`
- `plotting/plot_figures.ipynb` — makes the panels from the deposited results
- `figures/` — the panels (PDF, PNG)

## Source data

`source_data_excel/` has the plotted x–y values of every figure as Excel workbooks, one folder per figure (`Fig2`–`Fig7`, `SI_fig1`–`SI_fig6`) and one sheet per panel.

## Requirements

- multiHDXer (released separately) in a conda env `MULTIHDXER_ENV` (reweighting)
- Python 3 with numpy, pandas, matplotlib, jupyter (plotting)

Trajectories and AlphaFold3/AFsample3 models release separately.
