#!/bin/bash
#SBATCH --job-name=ncxmj_no_reweighting_apo
#SBATCH --ntasks=1
#SBATCH --time=08:00:00
#SBATCH --cpus-per-task=1
#SBATCH --account=fmarinelli

source ~/miniconda3/etc/profile.d/conda.sh
conda activate MULTIHDXER_ENV

trajfolders="../../inputs/grid_nbins50/"
iniweights="../../inputs/grid_nbins50/eqpop_bin_weights_3ens.dat"
ratefile="../../inputs/grid_nbins50/Intrinsic_rates.dat"
exptfile1="../../inputs/WT_apo_fracD_t1.dat"
times="0.25"

temp=277.15
baserate=0.001
scalefactor=1.005
pmit=100
maxiters=1000000
mc_refvar=0.003
mc_equilsteps=1000

outdir="mcsampl_norw_ps5_apo"
outprefix="${outdir}/${outdir}_"
mkdir -p $outdir

export trajfolders iniweights ratefile exptfile1 times
export temp baserate scalefactor pmit maxiters mc_refvar mc_equilsteps outprefix

python3 ../run_no_reweighting.py
