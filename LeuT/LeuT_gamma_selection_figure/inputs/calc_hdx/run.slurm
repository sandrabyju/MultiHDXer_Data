#!/bin/bash
#SBATCH --job-name=calchdx_LeuT
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --time=48:00:00
#SBATCH --account=fmarinelli
#SBATCH --output=calchdx_LeuT_%j.out
# ---------------------------------------------------------------------------
# Runs HDXer calc_hdx.py on the LeuT WT and Y268A protein-only simulations
# BestVendruscolo, using the same 4 dfrac
# timepoints as the back-exchange-corrected experimental data and a common
# segfile (segments are identical for WT and mutant).
#
# Each system reads its 3 production runs and writes into its own subdir
# calc_hdx/<system>/ (Contacts_/Hbonds_ .tmp + <system>_ .dat outputs).
# After both systems finish, the per-residue Contacts_/Hbonds_ files are
# concatenated (WT frames then Y268A frames) into calc_hdx/combined/ to give
# a single pooled ensemble for the back-exchange (multi-dataset) reweighting.
#
# Submit from slurm/:   sbatch run.slurm
# ---------------------------------------------------------------------------
set -euo pipefail

source ~/miniconda3/etc/profile.d/conda.sh
conda activate HDXER_ENV

# ===== EDIT PATHS / PARAMS =================================================
BASE="/scratch/g/fmarinelli/sbyju/HDX_systems/HDX_LeuT"
CALC_HDX="/scratch/g/fmarinelli/sbyju/git/HDXer/HDXer/calc_hdx.py"
TRAJDIR="$BASE/trajectory"
EXPDIR="$BASE/LeuT_HDX_data"
SEGFILE="$BASE/segfiles/LeuT_common_segs.txt"        # common WT/Y268A segments
OUTBASE="$BASE/calc_hdx"
TIMES="0.167 1.0 10.0 120.0"                          # dfrac timepoints (min)
METHOD="BestVendruscolo"
# save_detailed=True is REQUIRED: it writes the per-residue Contacts_/Hbonds_
# .tmp files that the reweighting step reads. Without it only .dat summaries
# are produced and reweighting has no input.
MOPT="{ 'save_detailed' : True }"
# ~60k frames x 8258 atoms per system: a single-pass load OOMs (>24 GB peak
# from mdtraj + contact-distance intermediates), so read in chunks of CHUNK
# frames to keep memory low. This also makes HDXer emit its df_convergence
# plot, which has a shape-mismatch bug -> tolerated by the wrapper below.
CHUNK=1000                                            # frames/chunk
SYSTEMS=(WT Y268A)                                    # systems to process
# ===========================================================================

[ -f "$SEGFILE" ] || { echo "ERROR: segfile not found: $SEGFILE"; exit 1; }

echo "=========================================="
echo "calc_hdx on LeuT simulations"
echo "Job ID: ${SLURM_JOB_ID:-nojob}   host: $(hostname)   start: $(date)"
echo "=========================================="

for sys in "${SYSTEMS[@]}"; do
    PSF="$TRAJDIR/LeuT_${sys}_protonly.psf"
    DCDS=("$TRAJDIR/LeuT_${sys}_protonly_run1.dcd" \
          "$TRAJDIR/LeuT_${sys}_protonly_run2.dcd" \
          "$TRAJDIR/LeuT_${sys}_protonly_run3.dcd")
    EXPFILE="$EXPDIR/LeuT_${sys}_expt_commonsegs.dat"
    OUTDIR="$OUTBASE/$sys"

    echo ""
    echo "---- $sys ----------------------------------------------"
    ok=1
    [ -f "$PSF" ]     || { echo "  missing topology: $PSF"; ok=0; }
    [ -f "$EXPFILE" ] || { echo "  missing expt file: $EXPFILE"; ok=0; }
    for d in "${DCDS[@]}"; do [ -f "$d" ] || { echo "  missing trajectory: $d"; ok=0; }; done
    [ "$ok" -eq 1 ] || { echo "  SKIP $sys: missing inputs"; continue; }

    # start from a clean dir: calc_hdx APPENDS to existing .tmp files
    rm -rf "$OUTDIR"
    mkdir -p "$OUTDIR"
    cd "$OUTDIR"
    echo "  outdir: $OUTDIR"
    echo "  top:    $PSF"
    echo "  dcds:   ${DCDS[*]}"

    # NOTE: calc_hdx writes all data (Contacts_/Hbonds_ .tmp, Intrinsic_rates,
    # fractions) BEFORE its final automatic plotting step. That df_convergence
    # plot (produced in the chunked path) has a known shape-mismatch bug and
    # can raise at the very end. We tolerate a nonzero exit here and instead
    # validate that the required .tmp files were written.
    set +e
    python "$CALC_HDX" \
        -t "${DCDS[@]}" \
        -p "$PSF" \
        -c "$CHUNK" \
        -m "$METHOD" \
        -log "${sys}_calc_hdx.log" \
        -out "${sys}_" \
        -seg "$SEGFILE" \
        -exp "$EXPFILE" \
        -dt $TIMES \
        -mopt "$MOPT"
    rc=$?
    set -e

    ncont=$(ls Contacts_chain_*_res_*.tmp 2>/dev/null | wc -l)
    nhbond=$(ls Hbonds_chain_*_res_*.tmp 2>/dev/null | wc -l)
    if [ "$ncont" -eq 0 ] || [ "$nhbond" -eq 0 ]; then
        echo "  ERROR: $sys calc_hdx produced no Contacts/Hbonds .tmp files (exit=$rc)." >&2
        echo "         Check that save_detailed is enabled and the log for real errors." >&2
        exit 1
    fi
    if [ "$rc" -ne 0 ]; then
        echo "  WARNING: $sys calc_hdx exited $rc (likely the known df_convergence plot bug)."
        echo "           Required data files are present, continuing."
    fi
    echo "  $sys done: Contacts=$ncont  Hbonds=$nhbond"
done

# ===== concatenate WT + Y268A into a single pooled ensemble ================
# Concatenation lives in a separate script so it can be rerun on its own
# without repeating calc_hdx. It restricts to segfile residues and checks they
# are common to both systems.
echo ""
echo "---- concatenate -> combined ---------------------------------"
CONCAT_SCRIPT="$BASE/slurm/concatenate_combined.slurm"
if [ -f "$CONCAT_SCRIPT" ]; then
    HDX_LEUT_BASE="$BASE" bash "$CONCAT_SCRIPT"
else
    echo "  concat script not found: $CONCAT_SCRIPT (run it separately)"
fi

echo ""
echo "All done at: $(date)"
