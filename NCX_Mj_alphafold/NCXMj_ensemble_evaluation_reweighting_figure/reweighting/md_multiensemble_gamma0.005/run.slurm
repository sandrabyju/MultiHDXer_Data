#!/bin/bash
#SBATCH --job-name=ncxmj_md_g0.005
#SBATCH --ntasks=1
#SBATCH --time=08:00:00
#SBATCH --cpus-per-task=1
#SBATCH --account=fmarinelli

source ~/miniconda3/etc/profile.d/conda.sh
conda activate MULTIHDXER_ENV

trajfolders="../../inputs/calc_hdx_combined/md/"
iniweights="../../inputs/md_initweights.dat"
ratefile="../../inputs/calc_hdx_combined/md/Intrinsic_rates_4C.dat"
exptfile1="../../inputs/hdx_wt_na_15s.dat"
exptfile2="../../inputs/hdx_5l6_na_15s.dat"
times="0.25"

gamma=0.005
gamma_scales=""
temp=300
baserate=$(awk -v gamma=$gamma 'BEGIN{print gamma/1000000}')
scalefactor=1.01
pmit=1000
maxiters=50000
mc_refvar=0.0005
mc_equilsteps=1000
prior_scale=5.0
scale_fact_min=1.0
scale_fact_max=-1.0

outdir="reweight_be_mcsampl_gamma${gamma}"
outprefix="${outdir}/${outdir}_"
mkdir -p $outdir

export trajfolders iniweights ratefile exptfile1 exptfile2 times
export gamma gamma_scales temp baserate scalefactor pmit maxiters mc_refvar mc_equilsteps prior_scale
export scale_fact_min scale_fact_max outprefix

python3 ../run_multiensemble.py
