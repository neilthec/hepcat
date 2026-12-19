# Integrated QED validation

Run from the root of the QED publication checkout. Generated projects, logs and
measurements belong under `tests/results/qed-mc`. The scripts do not need the
other HEPCAT checkout. The production path is `export.cpp` followed by
`example.py`. The latter builds and launches each generated program as in the
reader example. Its name refers to that workflow, and its family argument can
select any of the paper's 18 processes.

## Standard run

The build below uses the macOS development layout. Set `mgpython` to a Python
interpreter supported by the installed MadGraph. The C++ driver looks for
`../spinas`, `../CalcHEP/calchep_3.9.2` and `../MadGraph`, relative to the HEPCAT
root. The separate matrix-element checks need no repetition here.

```sh
d=tests/results/qed-mc
mgpython=/opt/homebrew/bin/python3.11
cmake -S csource -B "$d/build" -DCMAKE_BUILD_TYPE=Release
cmake --build "$d/build" --target hepcat_reduce test_external_export -j2
ctest --test-dir "$d/build" -R '^external_export$' --output-on-failure
c++ -O2 -std=c++17 -Icsource -I/opt/homebrew/include tests/qed-mc/export.cpp \
    "$d/build/libhepcat_reduce.a" -L/opt/homebrew/lib -lgmpxx -lgmp -o "$d/export"
"$mgpython" -B tests/qed-mc/example.py --family 4-1 --output "$d/defaults/4-1"
python3 -B tests/qed-mc/report.py
```

A tag `n-k` denotes n external legs, k charged pairs including the beams and
n − 2k photons. For example, `4-1` gives two photons, `4-2` gives Bhabha
scattering, `5-1` gives three photons and `6-2` gives a final charged pair and
two photons. Use n from 4 to 9 and k from 1 to floor(n/2). Start small.
Higher multiplicities can be expensive or unsupported by a native generator.

Each invocation requires a fresh output directory. To split jobs by model use
`--models native 4` and `--models 5` with distinct directories such as
`defaults/6-1` and `defaults/6-1-5`. Do not combine duplicates. Use another
results root for an independent repeat. To display a second run alongside
its original, use a fresh output directory under `repeats/defaults/`
inside the results root. Repeats do not replace the original. Use `--engines calchep` or
`--engines madevent` to run just one backend, for example when only its
generated defaults have changed. The summary separates superseded CalcHEP
grids into `earlier-grids.csv`. The optional `--native-library`
argument can supply a compatible, previously generated independent CalcHEP
squared matrix element for the native reference. The generated HEPCAT
projects always use the exported amplitude.

* The C++ driver retrieves the complete set of helicity representatives
  from the specified catalog and calls the public optimized SPINAS and
  external exporters. No generated amplitude or session file is patched by
  the test.
* CalcHEP uses `bin/run_vegas` in `build/results` with the generated session.
  The audit compares the session against the generated card, verifies any
  phase-space map, and checks both phases, iteration counts and saved integral.
  An interrupted integration can otherwise return a successful exit status.
* MadEvent runs `survey matched --accuracy=0.01 --points=5000 -f`, the
  documented example command. The audit checks the trial totals, iteration
  logs and stopping conditions for all active channels, along with
  the compiled coupling, electron mass, helicity summation, seed and cuts.
  The requested relative accuracy is a target and can be missed.
* The native references use a pure QED CalcHEP model and MadGraph's
  `sm-full` restricted to electron and photon interactions. They match the
  500 GeV beams, electron mass 0.0005 GeV and charge 0.31333. Native CalcHEP
  uses an independent rapidity-distance function and the generated acceptance
  card. If native CalcHEP reorders external particles, the test relabels
  only the sampling coordinates in the native reference. All acceptance
  cuts stay on the full aliases. Native MadGraph uses its own default cuts. Both include the beam spin
  average and final-state identity factors. Generated matrix elements are
  never used as native references.
* Each engine records its result in `summary.json` as it finishes. Run
  `report.py` to regenerate `report.md`, `rates.csv`, `comparisons.csv` and
  `failures.csv`. Missing records remain pending. The default report only
  counts untouched runs under `defaults/`. A full family requires all six
  results. The screening limits are a 5% reported integration error and a
  largest pairwise difference of three combined errors. These are diagnostic
  thresholds. A shared generator seed can correlate runs. Parallel execution
  can change the samples even with the same seed. `--require-complete` exits
  unsuccessfully unless all 18 families meet both criteria.

## Other checks

For the Mathematica Readable three-photon example run a separate kernel with
`WolframKernel -script tests/qed-mc/wolfram.wl` using the same installation
layout and Python on PATH. In `tests/results/qed-mc/wolfram/eeAAA`, run
`cmake -S . -B build` followed by
`cmake --build build --target n_calchep eeAAA_madevent_process`. Use the
two integration commands in `examples/README.md`.

`calchep.py` and `madgraph.py` also support separate diagnostic runs with
specified grids and seeds. Their individual command-line options are listed
by `--help`. Such runs go to `ch/` and `mg/` or a separate diagnostic
directory. The reporting script keeps their results out of the default table.

The common-sample integral is a separate test. See [SHARED_MG.md](SHARED_MG.md)
for the independent MadGraph library. The following commands build the two
catalog evaluators using the matching long-double SPINAS build on macOS.

```sh
d=tests/results/qed-mc
mkdir -p "$d/shared/programs"
c++ -std=c++17 -O2 -Icsource -I/opt/homebrew/include tools/qed-model-rates/generate.cpp \
    "$d/build/libhepcat_reduce.a" -L/opt/homebrew/lib -lgmpxx -lgmp -o "$d/shared/generate"
for m in 4 5; do "$d/shared/generate" models "$m" "$d/shared/programs"; done
(cd "$d/shared/programs" && for src in *.cpp; do c++ -std=c++17 -dynamiclib "$src" -o "${src%.cpp}.dylib"; done)
c++ -O3 -std=c++17 -DWITH_LONG_DOUBLE -Itools/qed-model-rates -Icsource -I../spinas/include \
    -I../spinas -I/opt/homebrew/include tests/qed-mc/shared_model.cpp ../spinas/build/libspinas.a \
    -L/opt/homebrew/lib -lgmpxx -lgmp -o "$d/shared/shared_model"
python3 -B tests/qed-mc/shared.py 4-1 --engines mg 4 5
```

The phase-space sampler draws angular coordinates and transverse momentum
ratios, then solves energy conservation with the external masses fixed.
Rejected proposals have zero weight. Each accepted point carries the same
phase-space, flux and pb conversion factors for every evaluator. Use
`calchep.py FAMILY --shared-events DIRECTORY` for an independent CalcHEP
contribution before refreshing that sample's summary. The paired differences
test both integrands on a common integration grid. They do not establish
convergence of the absolute cross sections or test an event generator.
`two_body.py` integrates in the cosine of the scattering angle with the
exact two-body acceptance limits and requires the standalone native
libraries under `ch/lib` and `shared/mg`.

### Paired check of a compiled export

Before reclaiming a completed project, you can also use its own static
library on the existing common sample. This tests the generated arithmetic
and normalization independently of the two integration drivers. The example
below assumes a seven-leg family with three charged pairs and model 5.
Adjust the build directory and sample name to match your run. Keep only
one shared sample per family in this results directory.

```sh
tag=7-3-5
project="$d/defaults/7-3-5-sum"
sample="$d/shared/7-3-1500-20261921"
out="$d/paired-exports"
mkdir -p "$out"
c++ -std=c++17 -O2 -DWITH_LONG_DOUBLE -DPROCESS_CLASS=eeeeeeA \
    -I"$project/projects/$tag" -I../spinas/include tests/qed-mc/shared_export.cpp \
    "$project/mg/$tag/build/libeeeeeeA_process.a" ../spinas/build/libspinas.a -o "$out/$tag"
"$out/$tag" 3 "$sample/momenta.bin" "$out/$tag.tmp" && mv "$out/$tag.tmp" "$out/$tag.bin"
python3 -B tests/qed-mc/report.py
```

## Focused regression tests

```sh
python3 -B tests/qed-mc/test_integration.py -v
WolframKernel -script tests/qed-mc/aliases.wl
ch=../CalcHEP/calchep_3.9.2
for name in aliases shells; do
  c++ -std=c++17 -O2 -DWITH_LONG_DOUBLE -Isource/internal/export -I../spinas/include \
    -I"$ch/include" -I"$ch/c_source/num/include" -I"$ch/c_source/chep_crt/include" \
    -I"$ch/c_source/getmem/include" "tests/qed-mc/$name.cpp" -o "$d/$name"
  "$d/$name"
done
```
