#!/usr/bin/env bash
# Keep the first 2, 3 or 4 time points (0.167, 1, 10, 120 min) of each data file -> *_{t1t2,t1t2t3,t1t2t3t4}.dat
set -euo pipefail
cd "$(dirname "$0")"
declare -A COLS=([t1t2]="3 4" [t1t2t3]="3 4 5" [t1t2t3t4]="3 4 5 6")
for ts in t1t2 t1t2t3 t1t2t3t4; do
  for stem in LeuT_WT_expt_commonsegs LeuT_Y268A_expt_commonsegs \
              LeuT_WT_expt_commonsegs_uncorr LeuT_Y268A_expt_commonsegs_uncorr; do
    awk -v cols="${COLS[$ts]}" 'BEGIN{n=split(cols,c," ")} /^#/{next} NF>=2 {printf "%s %s",$1,$2; for(i=1;i<=n;i++) printf "\t%s",$(c[i]); printf "\n"}' \
        "${stem}.dat" > "${stem}_${ts}.dat"
  done
done
