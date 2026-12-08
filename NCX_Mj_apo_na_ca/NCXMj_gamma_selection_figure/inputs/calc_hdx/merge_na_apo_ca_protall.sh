#!/bin/bash
# merge_na_apo_ca_protall.sh
# Concatenates per-residue Contacts/Hbonds .tmp files from the protonly=False
# calc_hdx outputs (out_3na_protall, out_2na_protall, out_apo_protall, out_ca_protall)
# into a single combined directory for binning / reweighting.
#
# Mirrors merge_na_apo_ca.sh exactly (same source order, same frame-count fix for
# res_304) so that the resulting frame ordering matches out_na_apo_ca_combined.
# This is REQUIRED so the existing OC/IC bin assignment (bin_info.npz) stays valid.

set -euo pipefail

CALCHDX="/scratch/g/fmarinelli/sbyju/HDX_systems/HDX_Ncxmj_apo_na_ca/calc_hdx"
SRC_DIRS=("${CALCHDX}/out_3na_protall" "${CALCHDX}/out_2na_protall" "${CALCHDX}/out_apo_protall" "${CALCHDX}/out_ca_protall")
OUTDIR="${CALCHDX}/out_na_apo_ca_protall_combined"

mkdir -p "${OUTDIR}"

# Expected frames per folder (from a normal residue)
NFRAMES_3NA=$(wc -l < "${SRC_DIRS[0]}/Contacts_chain_0_res_40.tmp")
NFRAMES_2NA=$(wc -l < "${SRC_DIRS[1]}/Contacts_chain_0_res_40.tmp")
NFRAMES_APO=$(wc -l < "${SRC_DIRS[2]}/Contacts_chain_0_res_40.tmp")
NFRAMES_CA=$(wc -l < "${SRC_DIRS[3]}/Contacts_chain_0_res_40.tmp")
EXPECTED_FRAMES=("${NFRAMES_3NA}" "${NFRAMES_2NA}" "${NFRAMES_APO}" "${NFRAMES_CA}")
TOTAL_EXPECTED=$((NFRAMES_3NA + NFRAMES_2NA + NFRAMES_APO + NFRAMES_CA))

merged=0
fixed=0
for prefix in Contacts Hbonds; do
  for f in "${SRC_DIRS[0]}"/${prefix}_chain_0_res_*.tmp; do
    base=$(basename "$f")

    # Concatenate, truncating each source to its expected frame count
    > "${OUTDIR}/${base}"
    for i in 0 1 2 3; do
      src="${SRC_DIRS[$i]}/${base}"
      nlines=$(wc -l < "${src}")
      if [ "${nlines}" -ne "${EXPECTED_FRAMES[$i]}" ]; then
        head -n "${EXPECTED_FRAMES[$i]}" "${src}" >> "${OUTDIR}/${base}"
        fixed=$((fixed + 1))
      else
        cat "${src}" >> "${OUTDIR}/${base}"
      fi
    done
    merged=$((merged + 1))
  done
done

# Copy intrinsic rates, removing duplicate residue 304 (C-terminus detected twice)
awk '!seen[$1]++' "${SRC_DIRS[0]}/NCX_3Na_Intrinsic_rates.dat" > "${OUTDIR}/Intrinsic_rates.dat"

echo "Merged ${merged} files into: ${OUTDIR}"
echo "Fixed ${fixed} files with wrong frame count (truncated to expected)"
echo ""
echo "Frames per source:"
echo "  out_3na_protall: ${NFRAMES_3NA}"
echo "  out_2na_protall: ${NFRAMES_2NA}"
echo "  out_apo_protall: ${NFRAMES_APO}"
echo "  out_ca_protall:  ${NFRAMES_CA}"
echo "  combined:        ${TOTAL_EXPECTED}"
echo ""
echo "Sanity check: combined frame count should match out_na_apo_ca_combined"
echo "  out_na_apo_ca_combined: $(wc -l < "${CALCHDX}/out_na_apo_ca_combined/Contacts_chain_0_res_40.tmp" 2>/dev/null || echo '?')"
