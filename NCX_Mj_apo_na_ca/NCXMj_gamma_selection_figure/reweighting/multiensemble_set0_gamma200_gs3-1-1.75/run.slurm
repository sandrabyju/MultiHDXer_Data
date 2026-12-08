#!/bin/bash
#SBATCH --job-name=ncxmj_multiensemble_set0_g200
#SBATCH --ntasks=1
#SBATCH --time=08:00:00
#SBATCH --cpus-per-task=1
#SBATCH --account=fmarinelli

source ~/miniconda3/etc/profile.d/conda.sh
conda activate MULTIHDXER_ENV

trajfolders="../../inputs/split3/set0/"
iniweights="../../inputs/split3/set0/eqpop_bin_weights_3ens.dat"
ratefile="../../inputs/split3/set0/Intrinsic_rates.dat"
exptfile1="../../inputs/WT_Na_fracD_t1.dat"
exptfile2="../../inputs/WT_apo_fracD_t1.dat"
exptfile3="../../inputs/WT_Ca_fracD_t1.dat"
times="0.25"

gamma=200
gamma_scales="3 1 1.75"
temp=277.15
baserate=0.001
scalefactor=1.005
pmit=100
maxiters=1000000
mc_refvar=0.003
mc_equilsteps=1000
prior_scale=5
scale_fact_min=1.0
scale_fact_max=-1.0

outdir="reweight_b3eq_4cpa_gamma${gamma}_gs3-1-1.75"
outprefix="${outdir}/${outdir}_"
mkdir -p $outdir

export trajfolders iniweights ratefile exptfile1 exptfile2 exptfile3 times
export gamma gamma_scales temp baserate scalefactor pmit maxiters mc_refvar mc_equilsteps prior_scale
export scale_fact_min scale_fact_max outprefix

python3 ../run_multiensemble.py
