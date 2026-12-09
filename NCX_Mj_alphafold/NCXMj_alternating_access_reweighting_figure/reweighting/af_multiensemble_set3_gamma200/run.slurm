#!/bin/bash
#SBATCH --job-name=ncxmj_af_set3_g200
#SBATCH --ntasks=1
#SBATCH --time=08:00:00
#SBATCH --cpus-per-task=1
#SBATCH --account=fmarinelli

source ~/miniconda3/etc/profile.d/conda.sh
conda activate MULTIHDXER_ENV

trajfolders="../../inputs/split3/set3/"
iniweights="../../inputs/split3/set3/grid_initial_weights_eqOFIF.dat"
ratefile="../../inputs/split3/set3/f40_Intrinsic_rates.dat"
exptfile1="../../inputs/hdx_wt_na_15s.dat"
exptfile2="../../inputs/hdx_5l6_na_15s.dat"
times="0.25"

gamma=200.0
gamma_scales="5 1"
temp=300
baserate=0.001
scalefactor=1.005
pmit=100
maxiters=50000
mc_refvar=0.003
mc_equilsteps=1000
prior_scale=1.0
scale_fact_min=1.0
scale_fact_max=-1.0

outdir="reweight_bexc_gamma${gamma}"
outprefix="${outdir}/${outdir}_"
mkdir -p $outdir

export trajfolders iniweights ratefile exptfile1 exptfile2 times
export gamma gamma_scales temp baserate scalefactor pmit maxiters mc_refvar mc_equilsteps prior_scale
export scale_fact_min scale_fact_max outprefix

python3 ../run_multiensemble.py
