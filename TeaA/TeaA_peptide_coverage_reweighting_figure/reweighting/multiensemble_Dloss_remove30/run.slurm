#!/bin/bash
#SBATCH --job-name=multiens_remove30
#SBATCH --ntasks=1
#SBATCH --time=48:00:00
#SBATCH --cpus-per-task=1
#SBATCH --account=fmarinelli

source ~/miniconda3/etc/profile.d/conda.sh
conda activate MULTIHDXER_ENV

trajfolders="/scratch/g/fmarinelli/sbyju/HDX_systems/HDX_TeAA/generate_artificial_data/calc_hdx_all/"
ratefile="/scratch/g/fmarinelli/sbyju/HDX_systems/HDX_TeAA/generate_artificial_data/calc_hdx_all/TeaA_all_Intrinsic_rates.dat"
exptfile1="../../inputs/removed/exp_artificial_60_closed_40_open_scaled_10_remove30pct.dat"   # 40% open / 60% closed
exptfile2="../../inputs/removed/exp_artificial_40_closed_60_open_scaled_10_remove30pct.dat"   # 60% open / 40% closed

gamma=100.0
baserate=0.001
pmit=100
scalefactor=1.005
maxiters=1000000

outdir="reweight_be_mcmin_gamma${gamma}"
outprefix="${outdir}/reweight_be_mcmin_gamma${gamma}_"
mkdir -p $outdir

export trajfolders ratefile exptfile1 exptfile2
export gamma baserate pmit scalefactor maxiters outprefix

python3 ../run_multiensemble.py
