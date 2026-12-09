#!/usr/bin/env bash
#SBATCH --job-name=hepcat-sm6
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=02:00:00
#SBATCH --output=tests/results/hepcat-sm6-%j.log
#
# Submit from a HEPCAT checkout. Supply any account/partition options before
# the script name, and load your site's CMake, C++17 compiler and GMP first.
#   mkdir -p tests/results
#   sbatch tests/SM-6-point/run.slurm h h h h h h
# HEPCAT_WORK can name a persistent shared scratch directory for builds and runs.
# HEPCAT_POINTS defaults to 100000. HEPCAT_SEED defaults to the launch time in
# seconds. Both are captured in the run directory.
set -euo pipefail
if (( $# == 0 )); then set -- h h h h h h; fi
if (( $# != 6 )); then
    echo "Supply six all-incoming HEPCAT particle labels." >&2
    exit 2
fi
cd "${HEPCAT_ROOT:-${SLURM_SUBMIT_DIR:?Submit with sbatch from the HEPCAT checkout}}"
root=$(pwd -P)
work=${HEPCAT_WORK:-"$root/tests/results/sm-six-point"}
mkdir -p "$work"
work=$(cd "$work" && pwd -P)
job=$(mktemp -d "$work/job-${SLURM_JOB_ID:?}-XXXXXX")
workers=${SLURM_CPUS_PER_TASK:?}
echo "Output directory: $job"
if git rev-parse --verify HEAD > "$job/revision.txt" 2>/dev/null; then
    git status --short --untracked-files=no > "$job/checkout-status.txt"
else
    echo "Source snapshot without Git revision" > "$job/revision.txt"
fi
sha256sum models/{amps,vars,func,prtcls}{1,2}.mdl \
    tests/reference-models/calchep/{lgrng,vars,func,prtcls}1.mdl > "$job/model-hashes.txt"
build="$work/build"
trap 'rm -f -- "$job/hepcat-sm-six-point"' EXIT
# Multiple submissions may share a build. Finish generating and linking the
# executable before making a job-local copy that can run independently.
(
    flock -x 9
    cmake -S "$root/tests/SM-6-point" -B "$build" -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=OFF
    cmake --build "$build" --target hepcat-sm-six-point --parallel "$workers"
    cp "$build/hepcat-sm-six-point" "$job/"
) 9>"$work/build.lock"
srun --ntasks=1 --cpus-per-task="$workers" "$job/hepcat-sm-six-point" "$root" "$job/result" \
    "${HEPCAT_POINTS:-100000}" "${HEPCAT_SEED:-$(date +%s)}" "$workers" "$@"
