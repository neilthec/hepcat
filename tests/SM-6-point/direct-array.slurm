#!/bin/bash
# Submit from an initialized direct sewing campaign directory with
# --array=0-(shards-1)%PARALLEL; PHASE is probe or audit.
set -euo pipefail
source /etc/profile.d/modules.sh
module load gcc12/12.2.0
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
ulimit -c 0
exec "${HEPCAT_PYTHON:-python3}" -B tools/direct-campaign.py work --work "$PWD" --phase "${1:?probe or audit}"
