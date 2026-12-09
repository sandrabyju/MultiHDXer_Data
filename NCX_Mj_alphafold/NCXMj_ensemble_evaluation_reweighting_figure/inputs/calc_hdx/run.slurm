#!/bin/bash
#SBATCH --job-name=calchdx_ncx
#SBATCH --array=1-3
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16gb
#SBATCH --time=48:00:00
#SBATCH --account=fmarinelli
#SBATCH --output=calchdx_ncx_%A_%a.out
# ---------------------------------------------------------------------------
# HDXer calc_hdx (BestVendruscolo, save_detailed) on the AFsample NCX models,
# one array task per msa_rand_fraction trajectory (f40, f50, f60), each writing
# Contacts_/Hbonds_ .tmp files into calc_hdx/<fraction>/.
# When all three finish, run concatenate.sh to build calc_hdx/combined
# (f40 then f50 then f60 = the frame order of all_prod.dcd / contacts_prod.csv).
#
# Topology is ref_f40_hdx.gro: ref_f40.gro with HISD -> HIS and ASPH -> ASP
# (mdtraj and HDXer do not know the pdb2gmx names; HDXer still treats Asp 240
# as protonated because it has HD2).
#
# Submit from calc_hdx/:   sbatch run.slurm
# ---------------------------------------------------------------------------
set -euo pipefail

source ~/miniconda3/etc/profile.d/conda.sh
conda activate HDXER_ENV

BASE="/scratch/g/fmarinelli/sbyju/HDX_alphafold3/HDX"
TRAJDIR="/scratch/g/fmarinelli/sbyju/HDX_alphafold3/analysis"
CALC_HDX="/scratch/g/fmarinelli/sbyju/git/HDXer/HDXer/calc_hdx.py"
TOP="$BASE/data/ref_f40_hdx.gro"
SEGFILE="$BASE/data/NCX_segs.txt"
EXPFILE="$BASE/data/hdx_wt_na_15s.dat"
TIMES="0.25"
METHOD="BestVendruscolo"
MOPT="{ 'save_detailed' : True, 'kint_params' : { 'Texp' : 277.15 } }"
CHUNK=1000

FRACS=(f40 f50 f60)
frac=${FRACS[$((SLURM_ARRAY_TASK_ID - 1))]}
DCD="$TRAJDIR/all_${frac}.dcd"
OUTDIR="$BASE/calc_hdx/$frac"

for f in "$TOP" "$SEGFILE" "$EXPFILE" "$DCD"; do
    [ -f "$f" ] || { echo "missing $f"; exit 1; }
done

# calc_hdx APPENDS to existing .tmp files, so start clean
rm -rf "$OUTDIR"
mkdir -p "$OUTDIR"
cd "$OUTDIR"
echo "$frac: $DCD -> $OUTDIR  (start $(date))"

# calc_hdx writes all data before its final df_convergence plot, which can
# fail in the chunked path; tolerate that and check the .tmp files instead.
set +e
python "$CALC_HDX" \
    -t "$DCD" \
    -p "$TOP" \
    -c "$CHUNK" \
    -m "$METHOD" \
    -log "${frac}_calc_hdx.log" \
    -out "${frac}_" \
    -seg "$SEGFILE" \
    -exp "$EXPFILE" \
    -dt $TIMES \
    -mopt "$MOPT"
rc=$?
set -e

ncont=$(ls Contacts_chain_*_res_*.tmp 2>/dev/null | wc -l)
nhb=$(ls Hbonds_chain_*_res_*.tmp 2>/dev/null | wc -l)
[ "$ncont" -gt 0 ] && [ "$nhb" -gt 0 ] || { echo "no Contacts/Hbonds .tmp files (exit $rc)"; exit 1; }
nframes=$(wc -l < "$(ls Contacts_chain_*_res_*.tmp | head -1)")
expected=$(wc -l < "$TRAJDIR/models_${frac}.txt")
[ "$nframes" -eq "$expected" ] || { echo "ERROR: $nframes frames written, expected $expected (exit $rc)"; exit 1; }
[ "$rc" -eq 0 ] || echo "calc_hdx exited $rc after writing all $nframes frames (likely the df_convergence plot)"
echo "$frac done: Contacts=$ncont Hbonds=$nhb frames=$nframes  ($(date))"
