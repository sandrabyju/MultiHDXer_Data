#!/bin/bash
#SBATCH --job-name=hdxer_60open_40closed_sigma0.01
#SBATCH --ntasks=1
#SBATCH --time=48:00:00
#SBATCH --cpus-per-task=1
#SBATCH --account=fmarinelli

source ~/miniconda3/etc/profile.d/conda.sh
conda activate MULTIHDXER_ENV

trajfolders="../../inputs/calc_hdx/calc_hdx_combined/"
ratefile="../../inputs/calc_hdx/calc_hdx_combined/TeaA_all_Intrinsic_rates.dat"
exptfile1="../../inputs/noisy/sigma_0.01/exp_artificial_40_closed_60_open_10.dat"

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
