#!/usr/bin/env bash
# Deuterium-uptake difference at 15 s between ion-bound and apo conditions, per peptide -> WT_deltaD_t1.dat
set -euo pipefail
cd "$(dirname "$0")"

paste WT_apo_fracD_t1.dat WT_Ca_fracD_t1.dat WT_Na_fracD_t1.dat |
  awk 'NR==1{print "# start end D_Ca-D_apo D_Na-D_apo (15 s)"} NR>1{printf "%d %d %.5f %.5f\n", $1, $2, $6-$3, $9-$3}' > WT_deltaD_t1.dat
