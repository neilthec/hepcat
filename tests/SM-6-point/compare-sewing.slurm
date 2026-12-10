#!/usr/bin/env bash
#SBATCH --job-name=sm-sewing
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=12G
#SBATCH --time=04:15:00
#
# From the factorization checkout, export the same environment used to build
# the native binary. For 388 rows and eight cases per array task, submit
#   sbatch --array=0-48%12 tests/SM-6-point/compare-sewing.slurm \
#     "$PWD" "$binary" "$manifest" "$new_output_dir" 900 8
# Each row runs both methods serially on the same node. Limit concurrency
# with the array's percent cap. An optional seventh argument gives validation
# its own budget after construction. Allow both budgets for both methods.
# HEPCAT_CASE_VMEM_MB can bound each process below the job's memory limit,
# allowing the next row to run if a particularly large construction fails.
set -euo pipefail
if (( $# < 6 || $# > 7 )); then
    echo "Usage: sbatch --array=... compare-sewing.slurm CHECKOUT BINARY MANIFEST OUTPUT SECONDS_PER_METHOD ROWS_PER_TASK [VALIDATION_SECONDS]" >&2
    exit 2
fi
root=$1
binary=$2
manifest=$3
output=$4
timeout=$5
rows_per_task=$6
if [[ ! $rows_per_task =~ ^[1-9][0-9]*$ || ! $timeout =~ ^[1-9][0-9]*$ ]]; then
    echo "Supply positive integer time and row limits." >&2
    exit 2
fi
time_options=(--timeout "$timeout")
if (( $# == 7 )); then
    if [[ ! $7 =~ ^[1-9][0-9]*$ ]]; then
        echo "Supply a positive validation time limit in seconds." >&2
        exit 2
    fi
    time_options+=(--validation-timeout "$7")
fi
workers=${SLURM_CPUS_PER_TASK:-1}
first=$(( SLURM_ARRAY_TASK_ID * rows_per_task ))
limit=$(( first + rows_per_task ))
count=$(( $(wc -l < "$manifest") - 1 ))
if (( first >= count )); then
    echo "Array index $SLURM_ARRAY_TASK_ID exceeds the manifest." >&2
    exit 2
fi
if (( limit > count )); then limit=$count; fi
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
if [[ -n ${HEPCAT_CASE_VMEM_MB:-} ]]; then
    if [[ ! $HEPCAT_CASE_VMEM_MB =~ ^[1-9][0-9]*$ ]]; then
        echo "HEPCAT_CASE_VMEM_MB must be a positive integer." >&2
        exit 2
    fi
    ulimit -v "$(( HEPCAT_CASE_VMEM_MB * 1024 ))"
fi
exit_code=0
# A replay manifest may have gaps. Keep the original indices so both the
# phase-space seed and the method order agree with the initial comparison.
while read -r index; do
    if [[ ! $index =~ ^[0-9]+$ ]]; then echo "Invalid case index" >&2; exit 2; fi
    if ! "${HEPCAT_PYTHON:-python3}" "$root/tests/SM-6-point/compare-sewing.py" run \
        --root "$root" --binary "$binary" --manifest "$manifest" --index "$index" \
        --output "$output" --points "${HEPCAT_POINTS:-100000}" --seed "${HEPCAT_SEED:-861811}" \
        --workers "$workers" "${time_options[@]}"; then
        # Each pair leaves both raw receipts; keep testing subsequent pairs.
        exit_code=1
    fi
done < <(awk -F '\t' -v start="$first" -v stop="$limit" 'NR >= start+2 && NR < stop+2 {print $1}' "$manifest")
exit "$exit_code"
