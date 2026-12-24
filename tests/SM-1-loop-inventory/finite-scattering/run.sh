#!/usr/bin/env bash
# Run one finite-scattering check and save compact records in a fresh folder.
set -euo pipefail
if [[ $# != 4 ]]; then
    echo "Usage: run.sh {host|zero|ml|me|confirm} INDEX RESULTS RUN_NUMBER" >&2
    exit 2
fi
tool=$(cd "$(dirname "$0")" && pwd)
root=$(cd "$tool/../../.." && pwd)
kind=$1
i=$2
run=$4
[[ "$run" =~ ^[1-9][0-9]*$ && "$i" =~ ^(0|[1-9][0-9]*)$ && "$i" -lt 55 ]] || exit 2
case "$kind" in
    host|zero|ml|me|confirm) ;;
    *) exit 2 ;;
esac
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
mkdir -p "$3/$kind-$run"
folder=$(cd "$3/$kind-$run" && pwd)/$i
mkdir "$folder"
scratch=$(mktemp -d "${SLURM_TMPDIR:-${TMPDIR:-/tmp}}/finite-XXXXXXXX")
cd "$scratch"
scratch=$PWD
export TMPDIR=$scratch
trap 'echo "Check $scratch if this run failed" >&2' ERR

case "$kind" in
    host)
        python3 "$tool/host.py" "$i" "$scratch/project" --build "$BUILD" \
            --spinas "$SP" --calchep "$CH" --madgraph "$MG"
        cp project/integration/{inputs.json,rates.tsv,finite.tsv} "$folder"
        if [[ -f project/integration/components.tsv ]]; then
            cp project/integration/components.tsv "$folder"
        fi
        ;;
    zero)
        python3 "$tool/zeros.py" "$i" "$scratch/project" --build "$BUILD" --spinas "$SP"
        cp project/integration.json project/integration/finite.tsv "$folder"
        ;;
    ml)
        python3 "$tool/reference.py" "$i" --mg "$MG" --ufo "$UFO"
        cp reference.tsv "$folder"
        ;;
    me|confirm)
        points=40
        iterations=3
        seed=$((23711+i))
        if [[ "$kind" == confirm ]]; then
            points=200
            iterations=4
            seed=$((6711+i))
        fi
        read -r a b c d <<< "$(python3 "$tool/sector.py" | awk -v i="$i" '$1 == i {print $2,$3,$4,$5}')"
        "$BUILD/hepcat-loop" "$root/models" "$a" "$b" "$c" "$d" --spinas "$scratch/project"
        python3 "$root/csource/sm_loop_hosts/native_mg.py" project/integration.json \
            --madgraph "$MG" --ufo "$UFO" --points "$points" --iterations "$iterations" \
            --seed "$seed" --output "$scratch/native"
        cp native/{inputs.json,rates.tsv,madloop_status.tsv} "$folder"
        ;;
esac
touch "$folder/passed"
cd "$folder"
if [[ "$scratch" == */finite-???????? ]]; then
    rm -rf -- "$scratch"
fi
