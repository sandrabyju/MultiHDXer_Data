#!/bin/bash
#SBATCH --job-name=hdx_concat
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=01:00:00
#SBATCH --account=fmarinelli
#SBATCH --output=concatenate_combined_%j.out
# ---------------------------------------------------------------------------
# Standalone concatenation of the per-residue Contacts_/Hbonds_ .tmp files from
# the WT and Y268A calc_hdx runs into calc_hdx/combined/, WITHOUT rerunning
# calc_hdx. Produces the pooled ensemble (WT frames then Y268A frames) for the
# back-exchange (multi-dataset) reweighting.
#
# Only residues that fall within the experimental segments (the segfile) are
# concatenated -- these are the only residues the reweighting actually uses.
# Before concatenating, the script CHECKS that every segfile residue that has
# data is present in BOTH systems; a segfile residue missing from one system
# would give that residue fewer frames than the others and corrupt the pooled
# ensemble, so the script aborts in that case.
#
# Run:  sbatch concatenate_combined.slurm     (or:  bash concatenate_combined.slurm)
# ---------------------------------------------------------------------------
set -euo pipefail

# ===== EDIT PATHS =========================================================
BASE="${HDX_LEUT_BASE:-/scratch/g/fmarinelli/sbyju/HDX_systems/HDX_LeuT}"
SEGFILE="$BASE/segfiles/LeuT_common_segs.txt"
OUTBASE="$BASE/calc_hdx"
WTDIR="$OUTBASE/WT"
MUTDIR="$OUTBASE/Y268A"
COMB="$OUTBASE/combined"
CHAIN=0                                    # chain index in the .tmp filenames
# ===========================================================================

[ -f "$SEGFILE" ] || { echo "ERROR: segfile not found: $SEGFILE" >&2; exit 1; }
[ -d "$WTDIR" ]   || { echo "ERROR: WT dir not found: $WTDIR" >&2; exit 1; }
[ -d "$MUTDIR" ]  || { echo "ERROR: Y268A dir not found: $MUTDIR" >&2; exit 1; }

# Residues covered by the experimental segments (inclusive union of ranges)
SEG_RESIDS=$(awk 'NF>=2 && $1 ~ /^[0-9]+$/ { for (i=$1; i<=$2; i++) print i }' "$SEGFILE" | sort -n -u)
n_seg=$(echo $SEG_RESIDS | wc -w)
echo "Segfile spans $n_seg residues (inclusive union of segment ranges)"

# ---- check phase: every segfile residue with data must be in BOTH systems ---
echo "Checking segfile residues are common to WT and Y268A ..."
mismatch=0
for pref in Contacts_chain_${CHAIN}_res Hbonds_chain_${CHAIN}_res; do
    for r in $SEG_RESIDS; do
        wtf="$WTDIR/${pref}_${r}.tmp"
        muf="$MUTDIR/${pref}_${r}.tmp"
        if [ -f "$wtf" ] && [ ! -f "$muf" ]; then
            echo "  MISMATCH ${pref}: res $r present in WT only" >&2; mismatch=$((mismatch+1))
        elif [ ! -f "$wtf" ] && [ -f "$muf" ]; then
            echo "  MISMATCH ${pref}: res $r present in Y268A only" >&2; mismatch=$((mismatch+1))
        fi
        # neither present -> proline / no-HN residue inside a segment: fine, skipped
    done
done
if [ "$mismatch" -ne 0 ]; then
    echo "ERROR: $mismatch segfile residue(s) not common to both systems -- aborting." >&2
    exit 1
fi
echo "Check passed: all segfile residues with data are common to both systems"

# ---- concatenate phase: WT frames then Y268A frames -------------------------
rm -rf "$COMB"; mkdir -p "$COMB"
for pref in Contacts_chain_${CHAIN}_res Hbonds_chain_${CHAIN}_res; do
    n=0
    for r in $SEG_RESIDS; do
        base="${pref}_${r}.tmp"
        if [ -f "$WTDIR/$base" ] && [ -f "$MUTDIR/$base" ]; then
            cat "$WTDIR/$base" "$MUTDIR/$base" > "$COMB/$base"
            n=$((n+1))
        fi
    done
    echo "  concatenated $n ${pref} files"
done

# keep both intrinsic-rate files for the reweighting kint_file argument
cp -f "$WTDIR/WT_Intrinsic_rates.dat"      "$COMB/LeuT_WT_Intrinsic_rates.dat"      2>/dev/null || true
cp -f "$MUTDIR/Y268A_Intrinsic_rates.dat"  "$COMB/LeuT_Y268A_Intrinsic_rates.dat"  2>/dev/null || true

echo "Done. Combined ensemble (segfile residues only) written to: $COMB"
