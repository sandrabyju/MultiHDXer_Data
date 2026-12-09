#!/bin/bash
# Join the per-fraction calc_hdx outputs into calc_hdx/combined, in the order
# f40, f50, f60 (= frame order of all_prod.dcd and contacts_prod.csv).
# Only residues inside the experimental segments are kept; each of them must be
# present in all three fractions.
#
#   bash concatenate.sh        (from calc_hdx/, after all array tasks finish)
set -euo pipefail

BASE="/scratch/g/fmarinelli/sbyju/HDX_alphafold3/HDX"
SEGFILE="$BASE/data/NCX_segs.txt"
FRACS=(f40 f50 f60)
COMB="$BASE/calc_hdx/combined"

SEG_RESIDS=$(awk 'NF>=2 && $1 ~ /^[0-9]+$/ { for (i=$1; i<=$2; i++) print i }' "$SEGFILE" | sort -n -u)

rm -rf "$COMB"; mkdir -p "$COMB"
for pref in Contacts_chain_0_res Hbonds_chain_0_res; do
    n=0
    for r in $SEG_RESIDS; do
        f="${pref}_${r}.tmp"
        have=0
        for fr in "${FRACS[@]}"; do [ -f "$BASE/calc_hdx/$fr/$f" ] && have=$((have+1)); done
        [ "$have" -eq 0 ] && continue                     # proline or first residue: no amide H
        [ "$have" -eq 3 ] || { echo "ERROR: $f missing in some fractions" >&2; exit 1; }
        cat "$BASE/calc_hdx/f40/$f" "$BASE/calc_hdx/f50/$f" "$BASE/calc_hdx/f60/$f" > "$COMB/$f"
        n=$((n+1))
    done
    echo "$pref: $n residues, $(wc -l < "$(ls "$COMB/${pref}"_*.tmp | head -1)") frames each"
done
echo "wrote $COMB"
