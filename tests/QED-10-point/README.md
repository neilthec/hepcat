# Ten-Point QED Reference Amplitudes

The formulas here were derived with a dedicated QED sewing driver. They provide an independent reference for testing the general C++ constructor. The validation results below apply to these reference formulas.

This catalog contains the connected tree amplitudes of single-flavor massive QED with ten incoming external legs. Each compressed JSON file gives one charged-pair sector as a signed permutation sum of external-spinor polynomials over propagator denominators. A choice of photon helicities and pole preference gives a particular amplitude. All massive external spins remain open. Charge conservation fixes the numbers of electrons and positrons to be equal. A tree with ten photons alone vanishes in this model.

| Electron-positron pairs | Photons | Helicity classes | Labeled photon assignments | Physical channels | Distinct products of propagators |
|---:|---:|---:|---:|---:|---:|
| 1 | 8 | 9 | 256 | 254 | 40,320 |
| 2 | 6 | 7 | 64 | 380 | 120,960 |
| 3 | 4 | 5 | 16 | 378 | 181,440 |
| 4 | 2 | 3 | 4 | 352 | 190,080 |
| 5 | 0 | 1 | 1 | 325 | 158,400 |

## Run the general constructor

From the repository root, the QED example calls the same `hepcat::amplitude::construct` function as the Standard Model example. It supplies the elementary vertices from model 3 and the lower amplitudes from model 4 or 5. It attaches the Feynman model for the final comparison. It does not read the five reference tables here.

```sh
cmake -S csource -B tests/results/qed-build -DCMAKE_BUILD_TYPE=Release
cmake --build tests/results/qed-build --target hepcat-qed
tests/results/qed-build/hepcat-qed --legs 10 --list
tests/results/qed-build/hepcat-qed --legs 10 --family eeAAAAAAAA --helicity '++++++++' --preference physical --workers 1 --skip-formulas
```

The list covers 25 helicity classes in each pole preference. A listed class is a requested calculation. A completed run writes its expression and validation report under its own output directory. For one pair and eight positive-helicity photons, the constructor prepared all 40,320 labeled diagrams and generated all 254 model channels with one worker. The exact prepared diagram sum fails the residues. On the electron cut containing legs 1, 7, 8, 9 and 10, two rational kinematic points require different overall rescalings. Adding one independently weighted continuation for each of seven groups of channels also gave incompatible conditions. The full run reached 4.25 GiB during factorization and was stopped to protect the laptop. No ten-point class has passed the general constructor and its validations. The numerical witnesses are recorded under `general_constructor` in [validation.json](validation.json).

A second constructive diagnostic starts exclusively from the signed model 4 residues. Shifting the square spinor of leg 3 and the angle spinor of leg 4 moves 128 of the 254 poles. All 128 contributions were obtained. Their sum agreed with four independent fixed-spin Feynman evaluations (maximum relative difference `8.18e-12`). Its projected residues matched the lower amplitudes on two tested cuts at two finite-field samples each. On a third cut, the sum of the termwise residues also agreed exactly in all four rational coefficients of $\mathbb{Q}(\sqrt{2},i)$ on two independent charts. Processing the terms separately used 914 MiB. The expanded tree has 957,693,388 leaves before simplification. The general constructor subsequently tried this collective continuation before forming a wide system of diagram coefficients. It reached characteristic-zero residue verification and was stopped at the 4.25 GiB memory limit after 377 seconds. Full residue, locality and high-energy validation of this candidate is pending.

The campaign is paused. The five-pair AllPhysical run was stopped by request during diagram generation and reduction after 326 seconds (peak resident memory 3,736 MiB). Both attempted families will need to restart construction. The dedicated sewing formulas and completed validation measurements are preserved here.

## Retrieve a reference amplitude

Run these commands from the repository root. The first prints the HEPCAT model row for two charged pairs and six photons in the specified order. The second prints the five-pair amplitude. The model row includes its coupling, all external permutations, the identical-fermion signs, and the chosen photon projections. Redirect it to a file to inspect or reuse it. The two preferences give the same row when there are no photons.

```sh
python3 tests/QED-10-point/catalog.py row 2 AllPhysical '++-++-'
python3 tests/QED-10-point/catalog.py row 5 AllSpurious
```

Use `--` before a helicity string beginning with a minus sign. The standard two-pair external ordering is `e,E,E,e`. Other sectors use alternating `e,E` pairs. The photons follow the charged legs.

To export all 25 representative rows together, use `python3 tests/QED-10-point/catalog.py rows AllPhysical` or select `AllSpurious`. This writes a ten-point table section to standard output.

## Call the independent reference in C++

The separate library entry point is `hepcat::generate_qed_amitude(process, blocks, preference)`.
See the [native example](../../csource/README.md#independent-single-flavor-qed-reference)
and the [two input blocks](../reference-models/qed-sewing). The separate
`test_qed_sewing_reference` program compares this reference amplitude with
Feynman diagrams at the same external spin states. These commands check every helicity class and
both pole forms at eight phase-space points each:

```sh
cmake --build tests/results/qed-build --target test_qed_sewing_reference
tests/results/qed-build/test_qed_sewing_reference . 10 8
```

The C++ function passed all 50 signed comparisons at seeds 2026112711 through
2026112718. The maximum relative difference was `7.77e-12` in the
two-pair sector with five negative-helicity photons in the spurious pole form.
The same signed check covered all helicity classes in both forms at six through
nine points, using eight points per case. The largest relative difference
among those runs was `1.94e-12`.

The following controls compare the general constructor directly with the new
function. Each used 100,000 signed phase-space points, electron mass 1,
charge 1/3, and the physical pole form.

| All-incoming process | Maximum relative difference |
|---|---:|
| `e,E,A.+,A.-` | `8.06e-14` |
| `e,E,A.+,A.+,A.-` | `1.27e-11` |
| `e,E,E,e,A.-` | `1.32e-11` |
| `e,E,A.+,A.+,A.+,A.+` | `7.11e-11` |

For an external check on macOS or Linux, build the following optional target.
It reads the external particles from the HEPCAT-generated MadGraph project and
the electron mass and fine-structure constant from its parameter card. Use a
standalone QED reference for electron-positron annihilation with zero widths.
The test compares one labeled assignment per photon-helicity class, summing
over every massive external spin. The following example uses the eight-photon
project with electron mass 1.5 and charge 1/3.

```sh
cmake --build tests/results/qed-build --target check_qed_sewing_madgraph
tests/results/qed-build/check_qed_sewing_madgraph . /path/to/libhepcat_madgraph.dylib 2 2026112741
```

Both pole forms passed at both points. The largest relative difference in
the squared spin sum was `7.50e-14`. Reading the charge directly from the parameter card reproduced agreement to `7.19e-14`. The same executable checked three charged pairs with zero, one and two photons at eight, four and two points per photon-helicity class, respectively. Four charged pairs without photons were checked at two points. Both pole forms passed every comparison, summing all 64 or 256 charged spin states. The largest relative difference among these four processes was `1.25e-13`.

The `cpp_sewing_api` entry in
[the validation record](validation.json) records the results for this function.

## Reference derivation and checks

The dedicated sewing driver takes the complete on-shell four-fermion amplitude and the emission numerator projected from its photon residue. The native sewing routine sums each internal massive spin, substitutes its channel momentum, and returns expressions containing only external spinors, electron masses, momentum insertions and propagators. Permutations of identical photons have positive sign. Permutations of like charged fermions carry their parity. The polynomial stores one representative for each orbit of denominator products, including its stabilizer divisor.

The external photon polarizations are applied after summing the permutations. `AllPhysical` projects with the first charged momentum and gives denominators proportional to its dot product with the photon. `AllSpurious` uses the next photon cyclically as the reference. The charged and neutral factorization poles still occur in this representation. All reference choices are explicit functions of external data.

In the compressed polynomial tables, a brace encloses a multi-digit leg label. For example, `[1{10}]` is the square bracket between legs 1 and 10. The HEPCAT model-row export uses explicit integer arguments.

To reconstruct every polynomial, build the native sewing executable and give the driver a new output directory. The driver runs one charged-pair sector at a time and discards each sector's temporary sewings after collecting its formula. `check` verifies the spin content and mass dimension of each monomial. It also checks the physical pole inventory for every helicity against both lower models and counts the pole products on each cut against the product of the two lower catalogs.

```sh
cmake -S csource -B tests/results/qed-build -DCMAKE_BUILD_TYPE=Release
cmake --build tests/results/qed-build --target hepcat-three-pair-photon-sewings hepcat-check-contracted-catalog hepcat-check-contracted-ward
python3 tests/QED-10-point/catalog.py rebuild-reference tests/results/qed-build/hepcat-three-pair-photon-sewings tests/results/qed-ten-rebuilt
python3 tests/QED-10-point/catalog.py check
```

For a signed numerical comparison against the independent QED Feynman amplitude, export a sector's spinor table. The point count and first seed are explicit arguments. The comparison runs every helicity representative in both pole preferences and reports the worst seed for each. The Ward check replaces each external photon polarization in turn with its own momentum. The validation record accompanies the formulas.

```sh
python3 tests/QED-10-point/catalog.py spinors 3 > tests/results/qed-build/10-3.spinors
tests/results/qed-build/hepcat-check-contracted-catalog tests/results/qed-build/10-3.spinors 32 2026112701
tests/results/qed-build/hepcat-check-contracted-ward tests/results/qed-build/10-3.spinors 1 2026112801
```

## Reference validation results

All 25 helicity classes passed the signed Feynman comparison in both pole forms at 32 phase-space points per class. The largest relative difference was `1.615e-11`, for three pairs and four photons with one negative helicity. All 280 photon Ward checks passed at a separate point, with a maximum scaled residual of `3.93e-14`.

For one pair and eight photons, MadGraph independently checked all 256 labeled photon-helicity assignments at one further point, summing the four massive spin states separately for each assignment. The largest relative difference for either form was `4.43e-14`. This run used electron mass 1.5, charge 1/3 and zero widths. Reproduce it with the existing `check-contracted-external.cpp` driver using arguments `10-1.spinors MADGRAPH_LIBRARY 1 2026112901 1.5`. The other four sectors have signed Feynman comparisons. External CalcHEP checks and a 100,000-point validation campaign remain open.

The native model reader accepted all 50 exported rows. Three signed evaluations per row also checked its exported numerator and helicity projections before the external permutations. The full permutation sums were used in the Feynman, Ward and MadGraph comparisons. The per-class discrepancies, seeds and formula digests are in [the validation record](validation.json).
