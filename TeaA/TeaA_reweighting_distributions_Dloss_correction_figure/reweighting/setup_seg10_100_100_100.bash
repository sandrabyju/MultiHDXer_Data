#!/usr/bin/env bash
# Set up seg10 reweighting for the 100% closed / open / intermediate targets:
#   1. Multi-ensemble multiHDXer (N=3, deuterium-loss correction fitted) on uncorrected (scaled) data
#   2. Traditional HDXer (N=1 per state) on corrected (unscaled) data
#   3. Traditional HDXer (N=1 per state) on uncorrected (scaled) data
# Existing run directories are never overwritten.
set -euo pipefail

ROOT="/scratch/g/fmarinelli/sbyju/HDX_systems/HDX_TeAA/test_HDXer_N/seg10_100_100_100"
SEGDIR="${ROOT}/generate_segment"
TRAJ="/scratch/g/fmarinelli/sbyju/HDX_systems/HDX_TeAA/generate_artificial_data/calc_hdx_all/"
RATES="/scratch/g/fmarinelli/sbyju/HDX_systems/HDX_TeAA/generate_artificial_data/calc_hdx_all/TeaA_all_Intrinsic_rates.dat"
SEG=10
GAMMAS="0.1 1.0 10.0 100.0 200.0 1000.0"
STATES=(closed open intermediate)

cd "$ROOT"

for s in "${STATES[@]}"; do
  for f in "${SEGDIR}/exp_artificial_100_${s}_${SEG}.dat" "${SEGDIR}/exp_artificial_100_${s}_scaled_${SEG}.dat"; do
    [[ -f "$f" ]] || { echo "Missing $f -- run generate_segment/run_seg_3.py first"; exit 1; }
  done
done

make_submit() {
  local dir=$1 jobtag=$2
  cat > "${dir}/submit.bash" <<EOF
#!/usr/bin/env bash
set -euo pipefail
gammas=(${GAMMAS})
for g in "\${gammas[@]}"; do
  echo "Submitting gamma=\$g"
  sbatch --job-name="${jobtag}_g\${g}" --export=ALL,GAMMA="\$g" run.slurm
done
EOF
  chmod +x "${dir}/submit.bash"
}

# New protocol, N=3, uncorrected data
BE_DIR="reweight_artificial_BE_scaled_allframes_100_100_100_mcmin_seg${SEG}"
if [[ -e "${BE_DIR}/run.slurm" ]]; then
  echo "SKIP ${BE_DIR} (already set up)"
else
  mkdir -p "$BE_DIR"
  cat > "${BE_DIR}/run.slurm" <<EOF
#!/bin/bash
#SBATCH --job-name=N3_seg${SEG}
#SBATCH --ntasks=1
#SBATCH --time=48:00:00
#SBATCH --cpus-per-task=1
#SBATCH --account=fmarinelli

source ~/miniconda3/etc/profile.d/conda.sh
conda activate MULTIHDXER_ENV
echo "=========================================="
echo "HDXer 3-Dataset Back-Exchange Reweighting (seg${SEG})"
echo "Job ID: \$SLURM_JOB_ID"
echo "Started at: \$(date)"
echo "=========================================="

trajfolders="${TRAJ}"
exptfile1="${SEGDIR}/exp_artificial_100_closed_scaled_${SEG}.dat"
exptfile2="${SEGDIR}/exp_artificial_100_open_scaled_${SEG}.dat"
exptfile3="${SEGDIR}/exp_artificial_100_intermediate_scaled_${SEG}.dat"
ratefile="${RATES}"

gamma=\${GAMMA:?GAMMA not set}
baserate=0.001
pmit=100
scalefactor=1.005
maxiters=1000000

outdir="reweight_be_mcmin_gamma\${gamma}"
outprefix="\${outdir}/reweight_be_mcmin_gamma\${gamma}_"
mkdir -p \$outdir

echo "Parameters:"
echo "  Gamma: \$gamma"
echo "  Base rate: \$baserate"
echo "  Max iterations: \$maxiters"
echo "  Output prefix: \$outprefix"

export trajfolders exptfile1 exptfile2 exptfile3 ratefile
export gamma baserate pmit scalefactor maxiters outprefix

python3 run_hdxer_backexchange.py

echo "=========================================="
echo "Job finished at: \$(date)"
echo "=========================================="
EOF

  cat > "${BE_DIR}/run_hdxer_backexchange.py" <<'EOF'
#!/usr/bin/env python
"""
multiHDXer multi-ensemble reweighting (3 datasets) with deuterium-loss correction.
Reads parameters from environment variables set by the slurm script.
"""
import os
import sys
from multiHDXer.reweighting import MaxEnt


def main():
    folders = [os.environ.get('trajfolders')]
    expt_files = [os.environ['exptfile1'], os.environ['exptfile2'], os.environ['exptfile3']]
    rates = os.environ['ratefile']
    outprefix = os.environ['outprefix']

    gamma = float(os.environ['gamma'])
    stepfactor = float(os.environ['baserate'])
    param_maxiters = int(os.environ['pmit'])
    stepfactor_scaling = float(os.environ['scalefactor'])
    maxiters = int(os.environ.get('maxiters', '5000'))
    times = [0.167, 1.0, 10.0, 60.0, 120.0]

    print(f"Trajectory folders: {folders[0]}")
    for i, f in enumerate(expt_files):
        print(f"Experimental file {i + 1}: {f}")
    print(f"Rates file: {rates}")
    print(f"gamma = {gamma}, stepfactor = {stepfactor}, stepfactor_scaling = {stepfactor_scaling}, "
          f"param_maxiters = {param_maxiters}, maxiters = {maxiters}")
    print(f"times = {times}")

    reweight_obj = MaxEnt(
        do_reweight=True,
        do_mcmin=True,
        do_multiensemble=True,
        stepfactor=stepfactor,
        stepfactor_scaling=stepfactor_scaling,
        param_maxiters=param_maxiters,
        maxiters=maxiters,
    )

    reweight_obj.run(
        gamma=gamma,
        data_folders=folders,
        kint_file=rates,
        exp_files=expt_files,
        times=times,
        restart_interval=100,
        out_prefix=outprefix,
    )

    print("\nJob completed successfully!")
    return 0


if __name__ == "__main__":
    sys.exit(main())
EOF
  make_submit "$BE_DIR" "N3_seg${SEG}"
  echo "Created ${BE_DIR}"
fi

# Traditional HDXer, N=1 per state
for s in "${STATES[@]}"; do
  for mode in noscale scale; do
    if [[ $mode == noscale ]]; then
      expt="${SEGDIR}/exp_artificial_100_${s}_${SEG}.dat"
    else
      expt="${SEGDIR}/exp_artificial_100_${s}_scaled_${SEG}.dat"
    fi
    dir="reweight_artificial_${s}_noBE_${mode}_allframes_seg${SEG}"
    if [[ -e "${dir}/run.slurm" ]]; then
      echo "SKIP ${dir} (already set up)"
      continue
    fi
    mkdir -p "$dir"

    cat > "${dir}/run.slurm" <<EOF
#!/bin/bash
#SBATCH --job-name=${s}_${mode}_seg${SEG}
#SBATCH --ntasks=1
#SBATCH --time=48:00:00
#SBATCH --cpus-per-task=1
#SBATCH --account=fmarinelli

source ~/miniconda3/etc/profile.d/conda.sh
conda activate MULTIHDXER_ENV
echo "=========================================="
echo "Traditional HDXer Reweighting (100% ${s}, ${mode}, seg${SEG})"
echo "Job ID: \$SLURM_JOB_ID"
echo "Started at: \$(date)"
echo "=========================================="

trajfolders="${TRAJ}"
exptfile1="${expt}"
ratefile="${RATES}"

gamma=\${GAMMA:?GAMMA not set}
baserate=0.001
pmit=100
scalefactor=1.005
maxiters=1000000

outdir="reweight_nobe_mcmin_gamma\${gamma}"
outprefix="\${outdir}/reweight_nobe_mcmin_gamma\${gamma}_"
mkdir -p \$outdir

echo "Parameters:"
echo "  Gamma: \$gamma"
echo "  Base rate: \$baserate"
echo "  Max iterations: \$maxiters"
echo "  Output prefix: \$outprefix"

export trajfolders exptfile1 ratefile
export gamma baserate pmit scalefactor maxiters outprefix

python3 run_hdxer_backexchange.py

echo "=========================================="
echo "Job finished at: \$(date)"
echo "=========================================="
EOF

    cat > "${dir}/run_hdxer_backexchange.py" <<'EOF'
#!/usr/bin/env python
"""
Traditional (single-dataset) HDXer reweighting, no back-exchange fitting.
Reads parameters from environment variables set by the slurm script.
"""
import os
import sys
from multiHDXer.reweighting import MaxEnt


def main():
    folders = [os.environ.get('trajfolders')]
    expt1 = os.environ['exptfile1']
    rates = os.environ['ratefile']
    outprefix = os.environ['outprefix']

    gamma = float(os.environ['gamma'])
    stepfactor = float(os.environ['baserate'])
    param_maxiters = int(os.environ['pmit'])
    stepfactor_scaling = float(os.environ['scalefactor'])
    maxiters = int(os.environ.get('maxiters', '5000'))
    times = [0.167, 1.0, 10.0, 60.0, 120.0]

    print(f"Trajectory folders: {folders[0]}")
    print(f"Experimental file: {expt1}")
    print(f"Rates file: {rates}")
    print(f"gamma = {gamma}, stepfactor = {stepfactor}, stepfactor_scaling = {stepfactor_scaling}, "
          f"param_maxiters = {param_maxiters}, maxiters = {maxiters}")
    print(f"times = {times}")

    reweight_obj = MaxEnt(
        do_reweight=True,
        do_mcmin=True,
        stepfactor=stepfactor,
        stepfactor_scaling=stepfactor_scaling,
        param_maxiters=param_maxiters,
        maxiters=maxiters,
    )

    reweight_obj.run(
        gamma=gamma,
        data_folders=folders,
        kint_file=rates,
        exp_file=expt1,
        times=times,
        restart_interval=100,
        out_prefix=outprefix,
    )

    print("\nJob completed successfully!")
    return 0


if __name__ == "__main__":
    sys.exit(main())
EOF
    make_submit "$dir" "${s}_${mode}_seg${SEG}"
    echo "Created ${dir}"
  done
done

cat > submit_all.bash <<'EOF'
#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
for d in reweight_artificial_*_seg10/; do
  echo "=== ${d%/}"
  (cd "$d" && bash submit.bash)
done
EOF
chmod +x submit_all.bash

echo
echo "Setup complete. Submit everything with: bash ${ROOT}/submit_all.bash"
