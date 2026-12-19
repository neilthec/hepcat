#!/bin/bash
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --time=01:00:00
#SBATCH --mem=4G
#SBATCH --job-name=mg-nlo-gen
# Submit from a fresh output directory with the absolute path to this script.
# Point TOOLS at tests/checks/qed-nlo-multi-mg and MG5 at a clean installation.
set -euo pipefail
: "${MG5:?Set MG5 first}" "${TOOLS:?Set TOOLS first}"
mkdir reference
cd reference
python3 -B "$TOOLS/setup.py" "$MG5"
python3 -B "$TOOLS/build.py"
python3 -B "$TOOLS/precision.py" libqp
