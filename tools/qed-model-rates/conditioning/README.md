# Three-photon collinear conditioning check

This benchmark evaluates the all-positive `e E A.+ A.+ A.+` amplitude directly from QED models 4 and 5. It compares the raw sum over the four incoming electron and positron spin assignments with a native QED Feynman calculation and a fixed-helicity MadGraph calculation at ten angles.

From the HEPCAT root, run the following with a MadGraph library generated for `e- e+ > a a a` and the matched parameter card for unit electron mass, electric charge `1/3` and zero widths.

```sh
python3 tools/qed-model-rates/conditioning/compare.py \
  --mg-library /path/to/eeAAA/mg/libhepcat_madgraph.dylib \
  --param-card /path/to/eeAAA/mg/process/Cards/param_card.dat
```

Use the `.so` library on Linux. The HEPCAT MadGraph exporter provides the fixed-helicity routine `hepcat_mg_evaluate` and the Fortran parameter-loading routines. Supply the library and card generated for this particle order. The photon helicities passed to MadGraph are all negative because its outgoing-state convention reverses the all-incoming photon helicities. The comparison uses neither an initial spin average nor a final-state symmetry factor.

The script builds the native calculation using CMake, a C++17 compiler and GMP, then writes `tests/results/qed-conditioning/report.json`. Use `--models` for a different model directory or `--hepcat-library` to reuse a matching native library. Each run records the hashes of both model files, the MadGraph library and the card. It also verifies the physical-pole result, both higher-precision results and the independent Feynman spin sum against MadGraph at every point.

The center-of-mass energy is 10 GeV. Photon 4 has twice the energy of photon 3, and their opening angle is `2 arctan(t)` for `t = 10^-1, ..., 10^-10`. The recoil photon and overall scale enforce momentum and energy conservation. The native kernel builds the common on-shell chart at high precision and rounds its spinors and scalar products for standard arithmetic. The wide evaluator uses the HEPCAT 160-bit precision target and promotes the same numerical charge supplied to the standard evaluator. MadGraph evaluates the rounded momenta in double precision. The relative difference uses the larger absolute spin sum as its denominator.

The included `measurements.json` records the QED-publication input hashes, the ten angles and their results on Apple arm64, where the native mantissa has 53 bits. The spurious-pole form at `t = 10^-10` differs from MadGraph by `2.23e-6` in native arithmetic and `1.96e-16` using the wide evaluator. The native physical-pole-only result gives `7.32e-16` at that point.
