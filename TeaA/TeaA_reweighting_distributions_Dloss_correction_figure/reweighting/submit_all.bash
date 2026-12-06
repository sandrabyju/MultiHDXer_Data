#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
for d in reweight_artificial_*_seg10/; do
  echo "=== ${d%/}"
  (cd "$d" && bash submit.bash)
done
