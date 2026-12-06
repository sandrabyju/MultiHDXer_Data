#!/usr/bin/env bash
set -euo pipefail
gammas=(0.1 1.0 10.0 100.0 200.0 1000.0)
for g in "${gammas[@]}"; do
  echo "Submitting gamma=$g"
  sbatch --job-name="intermediate_noscale_seg10_g${g}" --export=ALL,GAMMA="$g" run.slurm
done
