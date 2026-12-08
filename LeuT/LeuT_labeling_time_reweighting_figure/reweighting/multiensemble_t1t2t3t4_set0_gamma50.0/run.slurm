#!/bin/bash
#SBATCH --job-name=leut_multiensemble_t1t2t3t4_set0_g50.0
#SBATCH --ntasks=1
#SBATCH --time=48:00:00
#SBATCH --cpus-per-task=1
#SBATCH --account=fmarinelli

source ~/miniconda3/etc/profile.d/conda.sh
conda activate MULTIHDXER_ENV

trajfolders="../../inputs/grid_bw0p2_min6/set0/"
iniweights="../../inputs/grid_bw0p2_min6/set0/grid_initial_weights.dat"
ratefile="../../inputs/grid_bw0p2_min6/set0/LeuT_WT_Intrinsic_rates.dat"
exptfile1="../../inputs/LeuT_WT_expt_commonsegs_uncorr_t1t2t3t4.dat"
exptfile2="../../inputs/LeuT_Y268A_expt_commonsegs_uncorr_t1t2t3t4.dat"
times="0.167 1.0 10.0 120.0"

gamma=50.0
baserate=0.001
scalefactor=1.005
pmit=100
maxiters=50000
mc_refvar=0.003
mc_equilsteps=1000
prior_scale=100.0
scale_fact_min=1.0
scale_fact_max=-1.0

outdir="reweight_fracD_t1t2t3t4_gamma${gamma}"
outprefix="${outdir}/reweight_fracD_t1t2t3t4_gamma${gamma}_"
mkdir -p $outdir

export trajfolders iniweights ratefile exptfile1 exptfile2 times
export gamma baserate scalefactor pmit maxiters mc_refvar mc_equilsteps prior_scale
export scale_fact_min scale_fact_max outprefix

python3 ../run_multiensemble.py
