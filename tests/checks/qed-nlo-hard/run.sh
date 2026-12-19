#!/bin/sh
# Run in an empty scratch directory. Use the private MG copy and virtual
# tables from a completed qed-nlo-madloop check.
set -eu
here=$(cd "$(dirname "$0")" && pwd -P)
audit=$(cd "$1" && pwd -P)
if [ -n "$(ls -A)" ] || [ ! -f "$audit/inv.tsv" ] || [ ! -x "$audit/MG/bin/mg5_aMC" ]; then
    echo "Use an empty directory and supply the standalone MadLoop check directory." >&2
    exit 2
fi
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MAKEFLAGS=-j1
mkdir home
cp "$here/real.mg5" .
HOME="$PWD/home" "$audit/MG/bin/mg5_aMC" real.mg5 >gen.log 2>&1
for name in inv ann com moller bhabha; do
    make -C "$name/Source" libmodel libdhelas >"$name.make.log" 2>&1
    python3 "$here/slice.py" . "$name"
done
python3 "$here/combine.py" "$audit" . >slicing.tsv
cat slicing.tsv
