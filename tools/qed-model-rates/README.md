# QED model rate benchmark

This benchmark evaluates the amplitudes stored in HEPCAT QED models 4 and 5, including their overall factors. For each charged-pair family it computes the squared amplitude at a specified phase-space point for every labeled photon helicity, sums over the massive spins, and compares the results with the independent MadGraph and CalcHEP reference values supplied here. It also measures evaluation time, peak memory and the size of the generated C++ module.

## Run

Use Python 3.9 or later, CMake, a C++17 compiler, GMP and a long-double build of SPINAS on macOS or Linux. Build the SPINAS static library first if needed, from its checkout.

```sh
cmake -S . -B build -DPRECISION_TYPE=LONG_DOUBLE
cmake --build build --target spinas_static --parallel 2
```

From the HEPCAT root, the following runs both pole choices for one electron-positron pair and two photons at the first two validation points.

```sh
python3 tools/qed-model-rates/run.py --spinas /path/to/spinas --family 4 1 --points 2
```

Omit `--family 4 1 --points 2` to run both models across all 18 families. Repeat `--family LEGS PAIRS` to choose several processes. Use `--model 4` or `--model 5` to select one pole choice. The default input is the current checkout's `models/`. Pass `--models PATH` to reproduce a specific model revision or `--hepcat-library PATH` to reuse a matching native build. The two paper model file hashes appear below.

The build, family modules, per-point rates and final `manifest.json` go under `tests/results/qed-model-rates/`. Use `--output PATH` for a different directory. All reference data needed for the default checks are included. To use an independently generated reference set, give `--references DIRECTORY` with the same columns and seed grid as the two TSV files in `reference/`. Tab-separated files may be plain or gzip-compressed. `--no-reference` requests timing alone. The checked run exits unsuccessfully when a required reference is absent, an amplitude is nonfinite, or a relative difference exceeds `1e-7`.

## What is evaluated

The native HEPCAT model reader parses each process's canonical photon-helicity rows. For each family and model, the generator emits a C++ translation unit containing the arithmetic instructions, constants, and spinor-chain and propagator operands. For rows stored as a `LegOrbit`, it retains that model's own permutation groups, alternating signs, photon spinor substitutions, common factor and representative numerator. The evaluator applies the specified substitutions, accumulates the signed permutations at amplitude level, and then squares. It relabels the photon momenta to obtain every ordered helicity assignment. SPINAS supplies the external spinors, Weyl momentum matrices, row-matrix products and endpoint contractions. The propagators use scalar products of the supplied momenta.

For `k` electron-positron pairs and `N` photons, the incoming state is one electron and one positron. The other `k-1` pairs and the photons are outgoing. The inclusive squared matrix element includes the initial spin average and the final-state identical-particle factor, giving a denominator of `4 N! ((k-1)!)²`. The files with one entry per photon mask give the raw massive-spin sum before this division. A set mask bit denotes positive all-incoming helicity. These are pointwise matrix elements, without flux factors or a phase-space integral.

Each row of `measurements.tsv` describes one family and one model in a fresh process. Each process loads its own compiled module, builds the spin/permutation maps and warms up at a different point. Timed intervals include SPINAS wavefunction construction, evaluation for all helicities, spin sums and normalization. Phase-space generation, compilation, fixed-map construction and I/O are outside the timer. Elapsed wall time per point is divided by the number of repetitions. The table reports the median across points. Peak resident memory covers the whole worker, including maps, model-specific data and working storage. Source bytes count the process-specific C++ constants and operand arrays. These are distinct from the shared evaluator source, compiled module size and fully flattened SPINAS C++ export.

## Recorded run and independent references

The recorded run used Apple arm64, macOS 26.6.2, Apple clang 21.0.0 and the SPINAS long-double configuration. The generator used the QED-publication input from HEPCAT revision `0aa3d4ff3e92b5bc2fffa13b2352c34b8969c0f3`. The native HEPCAT and SPINAS source revisions were `c574156af1fa559f1254c7f35ac6cd85be580683` and `c8c69ff330d0845f1e5ea1116d049093683e92bf`, respectively. Timings and resident memory depend on the machine, compiler and system load.

| Publication input | SHA-256 |
|---|---|
| `amps4.mdl` | `bd2332e1fb39ec9e01a50944e2bc1eb0b694f7eef76a1c7fb06009af122bb80f` |
| `amps5.mdl` | `07c1b48e28b4bd2efa14f6e44bf134a80013a01ea93253b90484795a142d30d2` |

The independent rates use unit charged-fermion mass, charge `1/3`, zero widths and the same real external momenta from `hepcat::validation::sample_point`. The first seed is `900013 + 1000 (legs - 4) + 100 k`, then increments by one. The sample uses 24 points per family through seven legs and for the eight-leg one-pair process, and two for each remaining family. The reference files contain 278 inclusive MadGraph values, 264 native CalcHEP values for the 11 families where CalcHEP produced a process, and 3,790 MadGraph massive-spin sums for specified photon helicities. Each model is checked separately. An empty native CalcHEP field marks an unavailable process. The relative difference is the absolute difference divided by the larger absolute value. Maximum differences for each model and family appear in `measurements.tsv`.
