#!/bin/sh
# Standalone MadLoop virtual tests and loop-induced MadEvent survey.
set -eu
if [ "$#" -lt 2 ] || [ "$#" -gt 3 ]; then
    echo "Usage: sh run.sh MADGRAPH_DIRECTORY HEPCAT_NLO_BUILD [NODES]" >&2
    exit 2
fi
here=$(cd "$(dirname "$0")" && pwd -P)
root=$(cd "$here/../../.." && pwd -P)
mg=$(cd "$1" && pwd -P)
build=$(cd "$2" && pwd -P)
nodes=${3:-16}
grep -q '^version = 3.8.1$' "$mg/VERSION"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MAKEFLAGS=-j1 PYTHONDONTWRITEBYTECODE=1
# Isolate the generator configuration and the generated model from the
# installation. No MadFKS adjustments are needed for these two tests.
python3 - "$mg" <<'PY'
from pathlib import Path
import shutil
import sys
source = Path(sys.argv[1])
if Path.cwd().is_relative_to(source) or any(Path.cwd().iterdir()):
    raise SystemExit("Use a new empty working directory outside MadGraph.")
shutil.copytree(source, "MG", symlinks=True,
                ignore=shutil.ignore_patterns("__pycache__", "*.pyc", "installation-check"))
# MG compiles IREGI at export time. CutTools evaluates the amplitudes
# here, so avoid the expensive optimization of that unused library.
makefile = Path("MG/vendor/IREGI/src/makefile_ML5_lib")
if makefile.is_file() and not makefile.is_symlink():
    makefile.write_text(makefile.read_text().replace("\nFFLAGS=-O -g ", "\nFFLAGS=-O0 "))
config = Path("MG/input/mg5_configuration.txt")
if config.is_symlink():
    raise SystemExit("Use an installation with a local MG configuration.")
# MG builds IREGI even though MLReductionLib=1 uses CutTools. Do not spend
# minutes optimizing the unused large Fortran routines on a portable system.
iregi = Path("MG/vendor/IREGI/src/makefile_ML5_lib")
if iregi.is_file() and not iregi.is_symlink():
    iregi.write_text(iregi.read_text().replace("\nFFLAGS=-O -g ", "\nFFLAGS=-O0 "))
with config.open("a") as output:
    output.write("\nauto_update = 0\nautomatic_html_opening = False\nnb_core = 1\n")
PY
python3 "$here/../qed-nlo-native/qedmodel.py" MG
mkdir home
cp "$here/virtual.mg5" "$here/light.mg5" .
HOME="$PWD/home" MG/bin/mg5_aMC virtual.mg5 >virtual.log 2>&1
python3 "$here/scan.py" --nodes "$nodes"
HOME="$PWD/home" MG/bin/mg5_aMC light.mg5 >light.gen 2>&1
python3 "$here/light.py"
"${CXX:-c++}" -std=c++17 -O2 -I"$root/csource" "$here/compare.cpp" \
    -L"$build" -lhepcat_qed_nlo "-Wl,-rpath,$build" -o compare-nlo
./compare-nlo "$root/models" "$nodes" light.dat
