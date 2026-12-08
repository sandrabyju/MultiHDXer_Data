#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
for d in */; do
  (cd "$d" && sbatch run.slurm)
done
