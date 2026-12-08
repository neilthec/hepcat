# Equal-helicity amplitudes from the QED model files

This check reads the independently generated C++ modules for one charged pair from models 4 and 5. For two through six photons it compares all four complex fermion-spin amplitudes with the Abelian permutation sum of Eq. (35) of A. Ochirov, JHEP 04 (2018) 089. For two through seven photons it also compares the massive-spin sum with a fixed-photon-helicity MadGraph process. The initial spin average and the identical-particle factor are omitted on both sides. The all-incoming positive-helicity photons cross to negative outgoing helicities.

First generate the family modules using the benchmark in the parent directory. For example, use its `--family 5 1` option to select three photons (five external legs, one charged pair). Set the charged-fermion mass to 1, electric charge to 1/3, and all widths to zero in the corresponding MadGraph standalone process. The reference library must expose HEPCAT's fixed-helicity MadGraph adapter and the process's parameter-card initialization functions.

Build the additional check in the CMake build directory that the parent benchmark created:

```sh
cmake --build tests/results/qed-model-rates/build --target qed-equal-helicity
```

Run from the repository root with the matching modules, MadGraph library, and parameter card. This example selects three photons and 100 phase-space points, starting at offset zero:

```sh
test_dir=tests/results/qed-model-rates
"$test_dir/build/qed-equal-helicity" 3 100 0 "$test_dir/programs" \
  /path/to/libhepcat_madgraph.dylib /path/to/process/Cards/param_card.dat
```

The output reports the maximum discrepancy, its seed, and the number above `1e-7` for each model and comparison. A nonzero exit status signals a threshold violation or unavailable input. The phase-space seed is `202612080000 + 1000000 * photons + offset`, then increments for each point. The signed comparison uses the largest amplitude difference across the four spin assignments, divided by the largest modulus in either calculation. The squared-amplitude comparison uses the absolute rate difference divided by the larger rate.

The recorded study used 100,000 points at each multiplicity in double precision. For seven photons the production run batched spin states using the signed benchmark's arithmetic for exactly the same model expressions. At the first two points of each batch of 5,000 events, it also checked each of the four complex spin amplitudes against the ordinary model module evaluation. Floating-point evaluation order can affect the last digits of the maxima. The module format and model hashes are documented in the parent benchmark.

The publication run is recorded in [measurements.tsv](measurements.tsv). Each row gives the phase-space count, initial seed, largest relative difference, seed of that difference, and number of differences above the threshold for one model and photon multiplicity. The seven-photon rows contain the MadGraph comparison.
