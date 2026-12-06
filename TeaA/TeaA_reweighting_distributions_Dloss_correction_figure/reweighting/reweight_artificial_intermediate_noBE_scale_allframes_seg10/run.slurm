#!/bin/bash
#SBATCH --job-name=intermediate_scale_seg10
#SBATCH --ntasks=1
#SBATCH --time=48:00:00
#SBATCH --cpus-per-task=1
#SBATCH --account=fmarinelli

source ~/miniconda3/etc/profile.d/conda.sh
conda activate MULTIHDXER_ENV
echo "=========================================="
echo "Traditional HDXer Reweighting (100% intermediate, scale, seg10)"
echo "Job ID: $SLURM_JOB_ID"
echo "Started at: $(date)"
echo "=========================================="

trajfolders="/scratch/g/fmarinelli/sbyju/HDX_systems/HDX_TeAA/generate_artificial_data/calc_hdx_all/"
exptfile1="/scratch/g/fmarinelli/sbyju/HDX_systems/HDX_TeAA/test_HDXer_N/seg10_100_100_100/generate_segment/exp_artificial_100_intermediate_scaled_10.dat"
ratefile="/scratch/g/fmarinelli/sbyju/HDX_systems/HDX_TeAA/generate_artificial_data/calc_hdx_all/TeaA_all_Intrinsic_rates.dat"

gamma=${GAMMA:?GAMMA not set}
baserate=0.001
pmit=100
scalefactor=1.005
maxiters=1000000

outdir="reweight_nobe_mcmin_gamma${gamma}"
outprefix="${outdir}/reweight_nobe_mcmin_gamma${gamma}_"
mkdir -p $outdir

echo "Parameters:"
echo "  Gamma: $gamma"
echo "  Base rate: $baserate"
echo "  Max iterations: $maxiters"
echo "  Output prefix: $outprefix"

export trajfolders exptfile1 ratefile
export gamma baserate pmit scalefactor maxiters outprefix

python3 run_hdxer_backexchange.py

echo "=========================================="
echo "Job finished at: $(date)"
echo "=========================================="
