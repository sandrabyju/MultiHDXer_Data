#!/bin/bash
#SBATCH --job-name=hdxer_40open_remove20
#SBATCH --ntasks=1
#SBATCH --time=48:00:00
#SBATCH --cpus-per-task=1
#SBATCH --account=fmarinelli

source ~/miniconda3/etc/profile.d/conda.sh
conda activate MULTIHDXER_ENV

trajfolders="../../inputs/calc_hdx/calc_hdx_combined/"
ratefile="../../inputs/calc_hdx/calc_hdx_combined/TeaA_all_Intrinsic_rates.dat"
exptfile1="../../inputs/removed/exp_artificial_60_closed_40_open_10_remove20pct.dat"

gamma=100.0
baserate=0.001
pmit=100
scalefactor=1.005
maxiters=1000000

outdir="reweight_nobe_mcmin_gamma${gamma}"
outprefix="${outdir}/reweight_nobe_mcmin_gamma${gamma}_"
mkdir -p $outdir

export trajfolders ratefile exptfile1
export gamma baserate pmit scalefactor maxiters outprefix

python3 ../run_hdxer.py
