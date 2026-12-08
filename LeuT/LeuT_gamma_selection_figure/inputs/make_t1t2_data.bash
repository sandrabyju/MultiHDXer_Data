#!/usr/bin/env bash
# Keep the first two time points (0.167 and 1 min) of each data file -> *_t1t2.dat
set -euo pipefail
cd "$(dirname "$0")"
for stem in LeuT_WT_expt_commonsegs LeuT_Y268A_expt_commonsegs \
            LeuT_WT_expt_commonsegs_uncorr LeuT_Y268A_expt_commonsegs_uncorr; do
  awk -v cols="3 4" 'BEGIN{n=split(cols,c," ")} /^#/{next} NF>=2 {printf "%s %s",$1,$2; for(i=1;i<=n;i++) printf "\t%s",$(c[i]); printf "\n"}' \
      "${stem}.dat" > "${stem}_t1t2.dat"
done
