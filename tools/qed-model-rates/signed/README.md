# Signed checks of the stored QED amplitudes

This calculation compares the complex amplitude read from each row of HEPCAT models 4 and 5 with an independent Feynman calculation. For example, run the following from the repository root for a two-pair, seven-leg process. Use the path to a SPINAS checkout built in long-double mode.

```sh
python3 tools/qed-model-rates/signed/run.py \
  --spinas /path/to/spinas --family 7 2 --points 256
```

The two integers give the total number of external legs and the number of electron-positron pairs. The command tests both models and every stored photon-helicity row in that family. To repeat the complete study, omit `--family` and `--points`. The defaults cover four through nine external legs and 100,000 phase-space points per row. An individual nine-point row can take several minutes. The driver writes per-row JSON receipts and `signed-summary.tsv` under `tests/results/qed-signed`. Completed rows can be reused on the next invocation with the same inputs and build. The optional `--models` argument selects an explicit model directory. The published reference results use the model files on `QED-publication`.

## Kinematics and comparison

All external momenta are incoming. For (n) external legs and (k) pairs, the first random seed is `3140000000 + 1000000*n + 100000*k`. Each successive point increments it by one. All rows at the same (n,k) use identical momenta and external spin states. The mass is 1 and the electric charge is 1/3. `sample_point` supplies the same coherent two-component spin state to the two calculations on each massive leg. The photon helicities of the stored representative are in positive-then-negative order.

The constructive side reads the actual row selected from `amps4.mdl` or `amps5.mdl`. Through six external legs the driver uses HEPCAT's native expression evaluator. At seven through nine legs the common generator reads each row and emits its arithmetic and spinor chains, including its coefficient, denominators, permutation signs and photon-reference substitutions. The signed driver applies those permutations, reuses common arithmetic subexpressions, and evaluates eight independent events together in double precision. It checks its first two points per row against a separate scalar traversal of the generated expression.

The reference side evaluates the QED tree diagrams using the open Dirac currents in `csource/validation_dirac_current.hpp`. Its polarization vectors use independently selected reference spinors. Only its complex reference values are cached across the two model rows on the same event. The signed comparison retains both the magnitude and phase. Its relative difference is `abs(model - Feynman) / max(abs(model), abs(Feynman))`.

The threshold is `1e-7`. A larger raw difference, a nonfinite value, or zero for both amplitudes flags the point. For each flag the driver reconstructs that phase-space draw at higher precision and evaluates both the stored amplitude and the independent recursion on the reconstructed momenta and spinors. The replay requests 160 bits from GMP. The receipts retain the seed, the raw discrepancy and the replay result. The summary's `raw_flags` and `failed_after_replay` columns distinguish an initial flag from an unresolved discrepancy. A finite sample checks the stated kinematics and spin assignments.

## Publication results

Across the 134 stored model rows, the two calculations were compared 13,400,000 times. 0 comparisons exceeded the raw threshold or required a precision replay. The largest raw relative difference was 4.63e-09. The [per-row results](publication-results.tsv) give the worst seed and complex amplitudes for each stored row. The [input hashes and results by multiplicity](publication-inputs.json) identify the evaluated files and include a separate higher-precision evaluation of both amplitudes at the worst seed for each leg count.
