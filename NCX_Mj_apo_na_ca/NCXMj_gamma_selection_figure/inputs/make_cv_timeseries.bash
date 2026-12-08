#!/usr/bin/env bash
# Concatenates the PLUMED COLVAR files (time, extracellular contacts cv1, intracellular contacts cv2)
# in the frame order of the per-frame contacts/H-bonds: 3Na, 2Na, apo, Ca -> contacts_combined_na_apo_ca.dat
set -euo pipefail
cd "$(dirname "$0")"

out=contacts_combined_na_apo_ca.dat
> "$out"
for d in 3na 2na apo ca; do
  for f in $(ls colvar/$d/COLVAR_*_7.dat | sort -t_ -k2,2n); do
    grep -v '^#' "$f" >> "$out" || true   # COLVAR_25_7.dat (ca) has a header only
  done
done
