#!/usr/bin/env bash
# Build an isolated binary128 COLLIER 1.2.9 for the HEPCAT tensor bridge.
# Usage: bash build-collier-quad.sh /path/to/MG5_aMC /new/work/directory
set -euo pipefail
if [[ $# != 2 || ! -f $1/vendor/collier.tar.gz || -e $2 ]]; then
    echo 'Supply an MG5_aMC root with vendor/collier.tar.gz and a new output directory.' >&2
    exit 2
fi
archive=$(cd "$1" && pwd)/vendor/collier.tar.gz
mkdir -p "$2"
cd "$2"
tar -xzf "$archive" COLLIER-1.2.9
# Apply promotion only to COLLIER. The Fortran/C boundary in HEPCAT
# uses double precision and must be compiled without this option.
cat >promote <<'END'
#!/bin/sh
exec gfortran -freal-8-real-16 -fallow-argument-mismatch "$@"
END
chmod +x promote
cmake -S COLLIER-1.2.9 -B build -DCMAKE_Fortran_COMPILER="$PWD/promote" \
      -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel "${CMAKE_BUILD_PARALLEL_LEVEL:-2}"
echo "Configure a fresh HEPCAT build using -DHEPCAT_COLLIER_QUAD=ON -DCOLLIER_ROOT=$PWD/COLLIER-1.2.9"
