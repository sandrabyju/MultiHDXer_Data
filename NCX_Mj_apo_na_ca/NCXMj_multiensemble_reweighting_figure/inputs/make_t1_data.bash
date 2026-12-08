#!/usr/bin/env bash
# Keeps the 15 s (0.25 min) time point of WT_{Na,apo,Ca}_fracD.dat -> WT_{Na,apo,Ca}_fracD_t1.dat
set -euo pipefail
cd "$(dirname "$0")"

for cond in WT_Na WT_apo; do
  { echo "# Exposure times (min): 0.250"; tail -n +2 "${cond}_fracD.dat" | cut -c1-16; } > "${cond}_fracD_t1.dat"
done

awk 'NR==1{print "# Exposure times (min): 0.250"} NR>1{print $1, $2, $3}' WT_Ca_fracD.dat > WT_Ca_fracD_t1.dat
