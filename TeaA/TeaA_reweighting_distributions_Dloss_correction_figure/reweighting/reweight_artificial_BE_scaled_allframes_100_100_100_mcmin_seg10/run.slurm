#!/bin/bash
#SBATCH --job-name=N3_seg10
#SBATCH --ntasks=1
#SBATCH --time=48:00:00
#SBATCH --cpus-per-task=1
#SBATCH --account=fmarinelli

source ~/miniconda3/etc/profile.d/conda.sh
conda activate MULTIHDXER_ENV
echo "=========================================="
echo "HDXer 3-Dataset Back-Exchange Reweighting (seg10)"
echo "Job ID: $SLURM_JOB_ID"
echo "Started at: $(date)"
echo "=========================================="

trajfolders="../../inputs/calc_hdx/calc_hdx_combined/"
exptfile1="../../inputs/exp_artificial_100_closed_scaled_10.dat"
exptfile2="../../inputs/exp_artificial_100_open_scaled_10.dat"
exptfile3="../../inputs/exp_artificial_100_intermediate_scaled_10.dat"
ratefile="../../inputs/calc_hdx/calc_hdx_combined/TeaA_all_Intrinsic_rates.dat"

gamma=${GAMMA:?GAMMA not set}
baserate=0.001
pmit=100
scalefactor=1.005
maxiters=1000000

outdir="reweight_be_mcmin_gamma${gamma}"
outprefix="${outdir}/reweight_be_mcmin_gamma${gamma}_"
mkdir -p $outdir

echo "Parameters:"
echo "  Gamma: $gamma"
echo "  Base rate: $baserate"
echo "  Max iterations: $maxiters"
echo "  Output prefix: $outprefix"

export trajfolders exptfile1 exptfile2 exptfile3 ratefile
export gamma baserate pmit scalefactor maxiters outprefix

python3 run_hdxer_backexchange.py

echo "=========================================="
echo "Job finished at: $(date)"
echo "=========================================="
