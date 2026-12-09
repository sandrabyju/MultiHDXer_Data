#!/usr/bin/env bash
# Adds Gaussian noise to the seg10 datasets. Each mixture uses the same seed at every sigma
# and for both the D-loss and loss-free files, so only the noise amplitude changes.
set -euo pipefail
cd "$(dirname "$0")"

TIMES="0.167 1.0 10.0 60.0 120.0"
declare -A SEED=([60_closed_40_open]=13 [40_closed_60_open]=14)

mkdir -p noisy/sigma_0
for mix in 60_closed_40_open 40_closed_60_open; do
    for f in exp_artificial_${mix}_10.dat exp_artificial_${mix}_scaled_10.dat; do
        cp "$f" noisy/sigma_0/
    done
done

for sigma in 0.01 0.1; do
    mkdir -p noisy/sigma_${sigma}
    for mix in 60_closed_40_open 40_closed_60_open; do
        for f in exp_artificial_${mix}_10.dat exp_artificial_${mix}_scaled_10.dat; do
            python3 gen_noise_data.py -exp "$f" -error "$sigma" -dt $TIMES \
                -seed "${SEED[$mix]}" -out "noisy/sigma_${sigma}/$f"
        done
    done
done
