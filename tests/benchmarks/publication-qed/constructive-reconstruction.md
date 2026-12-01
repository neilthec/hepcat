# QED reconstruction from on-shell products

## Complete external-spinor catalog

The construction now covers all 18 massive single-species QED families from four through nine external legs. There are 67 independent photon-helicity assignments up to permutation, or 333 with the photon labels distinguished. Both QED factorization tables contain all 67 rows plus the cubic vertices. The earlier partial reconstruction below records the history of the calculation.

The only amplitude read by the external-polynomial constructor is the complete four-fermion amplitude. Its photon-pole residue supplies the two terms of the emission numerator. The constructive sewing contracts each massive on-shell spin index before substituting the sum of external momenta. The resulting rational functions contain external spinors, products of momenta and ordinary propagator denominators. The two pole forms specialize the same polynomial with different external reference choices. Independent Feynman and MadGraph calculations enter solely after the polynomial is fixed.

From the repository root, rebuild and verify the catalog in a fresh scratch directory:

```sh
cmake -S csource -B tests/results/contracted-build -DCMAKE_BUILD_TYPE=Release
cmake --build tests/results/contracted-build --target hepcat-three-pair-photon-sewings hepcat-check-contracted-catalog hepcat-check-contracted-model
cd tests/benchmarks/publication-qed
python3 reconstruct-contracted-catalog.py ../../results/contracted-build/hepcat-three-pair-photon-sewings ../../results/contracted
python3 write-contracted-models.py ../../../models ../../results/contracted ../../results/readback-models
../../results/contracted-build/hepcat-check-contracted-catalog ../../results/contracted/9-3.spinors 24 2026112401
../../results/contracted-build/hepcat-check-contracted-model ../../results/readback-models 4 ../../results/contracted/9-3.spinors
```

For each denominator the exact replay expands the printed permutations and the chirality partner, and compares each signed rational coefficient with the original contracted numerator. The numerical catalog check uses signed coherent massive spins. The model check retrieves every helicity row in the selected family and compares it with the external-spinor polynomial on three further evaluations. For the external rate check, compile `check-contracted-external.cpp` with HEPCAT and SPINAS, and give `replay-contracted-rates.py` the resulting executable, the spinor table directory, a JSON mapping of each family name to its MadGraph library under `mg`, and an output directory. The script evaluates each photon helicity, sums the massive spins, and compares with the archived CalcHEP rates where they exist.


### Reproducing the eight- and nine-point signed checks in Table 1

The signed comparison evaluates each massive-spin amplitude in both pole forms at the same on-shell kinematics as the independent Feynman calculation. A row uses the number of negative-helicity photons to label its photon-helicity multiset. The sample is shared across rows of a family. For $n$ external legs and $k$ electron-positron pairs, the first seed is `3140000000 + 1000000*n + 100000*k`. The next point increments it by one. Use 100,000 consecutive seeds per family. The existing `hepcat-check-contracted-catalog TABLE 100000 FIRST_SEED` runs the original interpreter. `contracted-validation.json` records the point count, raw maximum and corresponding seed for each row and pole form.

For a faster replay on a Clang or GCC machine, compile the numerator of each fraction once and evaluate four phase-space points together in binary64. Use the same native HEPCAT library and GMP include/link flags as for the scalar check. From the repository root, for the nine-point, three-pair family:

```sh
build=tests/results/contracted-build
bench=tests/benchmarks/publication-qed
table=tests/results/constructive-reconstruction/contracted/9-3.spinors
c++ -std=c++17 -O2 -ffp-contract=off -Icsource $CPPFLAGS \
    "$bench/check-contracted-batch.cpp" -o "$build/prepare-numerator"
"$build/prepare-numerator" "$table" > "$build/numerator-9-3.hpp"
c++ -std=c++17 -O2 -ffp-contract=off -Icsource -I"$build" $CPPFLAGS \
    '-DHEPCAT_SIGNED_KERNEL="numerator-9-3.hpp"' "$bench/check-contracted-batch.cpp" \
    "$build/libhepcat_reduce.a" $LDFLAGS -lgmpxx -lgmp -o "$build/check-signed-9-3"
"$build/check-signed-9-3" "$table" 12 3388810100 --check-scalar
"$build/check-signed-9-3" "$table" 100000 3149300000
```

The optional scalar check evaluates the original contracted polynomial as well on the same draws. The compiled numerator checks its input table's signature. The usual relative-error threshold is `1e-7`. Flagged comparisons print the helicity, pole choice, seed and raw residual to standard error. Table 2 uses its own complete spin-sum timer.

### Six-point helicities printed in the main text

The six-point section gives both pole forms for four photons with one or two negative helicities, and for two charged pairs with two equal or opposite photon helicities. The physical one-negative expression is a cyclic sum over the three positive photons. Verify the literal LaTeX against the constructive model and the regenerated spinor polynomials from this directory with `python3 check-six-point-manuscript.py /path/to/six-point-photon-helicities.tex ../../results/contracted ../../../models`. The check uses SymPy for exact scalar arithmetic. It reads the printed brackets, pole products, charge and photon exchanges, external spinor projections and prefactors.

An additional 100,000-point signed replay used first seed 3127411301 for four photons and 5218441771 for two photons. All eight requested case and pole combinations passed at relative tolerance 1e-7. The largest discrepancy in this set was 2.89e-9 for two charged pairs with opposite photon helicities and reference poles. The command is `hepcat-check-contracted-catalog TABLE 100000 FIRST_SEED`, with `6-1.spinors` and `6-2.spinors` as the respective tables.


The only inputs to each candidate are complete amplitudes of lower multiplicity, their on-shell internal-state sums, and the channel propagators. A shift in the table lists the photon whose square spinor changes followed by the photon whose angle spinor changes. The six-fermion row sums the nine massive cuts without a shift. All physical channels, including the photon poles omitted from that sum, enter validation.

Each row below passed all intrinsic checks and a separate signed comparison with the Feynman amplitudes. The seed for the 100,000-point comparisons was 20261124. “Maximum raw relative error” is the largest value before precision replay. A successful comparison can include a replay. CalcHEP and MadGraph have separate validations and were not run for these new forms.

| External legs (all incoming) | Shift | Intrinsic checks | Signed comparisons | Maximum raw relative error |
| --- | --- | ---: | ---: | ---: |
| e, E, E, e, A.-, A.- | 5, 6 | 23 | 100000 | 1.69237e-09 |
| e, E, E, e, A.+, A.- | 6, 5 | 23 | 100000 | 2.56389e-09 |
| e, E, E, e, A.+, A.+ | 5, 6 | 23 | 100000 | 2.63122e-08 |
| e, E, e, E, e, E | massive cuts | 21 | 100000 | 2.60346e-07 |
| e, E, A.-, A.-, A.-, A.- | 3, 4 | 17 | 100000 | 8.70564e-09 |
| e, E, A.+, A.-, A.-, A.- | 4, 3 | 17 | 100000 | 1.37341e-09 |
| e, E, A.+, A.+, A.-, A.- | 5, 3 | 17 | 100000 | 8.92795e-07 |
| e, E, A.+, A.+, A.+, A.- | 6, 3 | 17 | 100000 | 1.80418e-09 |
| e, E, A.+, A.+, A.+, A.+ | 3, 4 | 17 | 100000 | 1.71965e-08 |
| e, E, E, e, A.-, A.-, A.- | 5, 6 | 47 | 100000 | 3.45968e-09 |
| e, E, E, e, A.+, A.-, A.- | 6, 5 | 47 | 100000 | 7.13406e-09 |
| e, E, E, e, A.+, A.+, A.- | 7, 5 | 47 | 100000 | 3.84782e-09 |
| e, E, E, e, A.+, A.+, A.+ | 5, 6 | 47 | 100000 | 4.22405e-09 |
| e, E, A.-, A.-, A.-, A.-, A.- | 3, 4 | 33 | 100000 | 1.36613e-08 |
| e, E, A.+, A.-, A.-, A.-, A.- | 4, 3 | 33 | 100000 | 2.66993e-09 |
| e, E, A.+, A.+, A.-, A.-, A.- | 5, 3 | 33 | 100000 | 6.6107e-07 |
| e, E, A.+, A.+, A.+, A.-, A.- | 6, 3 | 33 | 100000 | 4.27922e-07 |
| e, E, A.+, A.+, A.+, A.+, A.- | 7, 3 | 33 | 100000 | 5.99844e-08 |
| e, E, A.+, A.+, A.+, A.+, A.+ | 3, 4 | 33 | 100000 | 3.80698e-09 |
| e, E, A.+, A.+, A.+, A.+, A.+, A.+ | 3, 4 | 65 | 100000 | 2.60928e-08 |

The remaining two seven-point helicities use charged sewings of the complete four-fermion amplitude and the photon residue described below. Each has 63 sewings, 42 physical channels, one spurious-pole check, one reference check and one high-energy check.

| External particles | Signed comparisons | Failures after replay | Maximum raw relative error | 160-bit replays | Maximum replay relative error |
| --- | ---: | ---: | ---: | ---: | ---: |
| e, E, e, E, e, E, A.+ | 100000 | 0 | 6.58799e-8 | 6 | 9.35893e-43 |
| e, E, e, E, e, E, A.- | 100000 | 0 | 1.0542e-7 | 6 | 5.67482e-42 |

## Reproducing a row

From the repository root, build the native driver. For example, the following reconstructs the mixed four-photon amplitude. Choose a fresh destination for the expression.

```sh
cmake -S csource -B tests/results/reconstruction -DCMAKE_BUILD_TYPE=Release
cmake --build tests/results/reconstruction --target hepcat-reconstruct-qed
tests/results/reconstruction/hepcat-reconstruct-qed . tests/results/mixed-six.expr 100000 5 3 1 e E A.+ A.+ A.- A.-
```

For an unshifted massive-cut sum, supply `0 0 1` after the point count. The driver fixes the candidate before it attaches the Feynman model. The signed comparison and the intrinsic checks must both pass before the driver writes an expression. The point count is per process. For the eight-point result the lower inputs use model 4 through six points and the reconstructed model 5 seven-point entries. Prepare the combined working directory with the command below and pass it as the first argument.

The six-point and ten seven-point rows were also written and reread with Mathematica. The factorization catalog uses model 5 for the shifted results, which can contain spurious poles. A separate physical representation requires its own checks. Pending rows keep their process keys and the Git revision of the withdrawn values. Both HEPCAT readers report them as unavailable. An omitted, identically vanishing process still returns zero.

## Reconstructing the sectors with several charged pairs

Use the QED four-fermion amplitude in model 4 as one on-shell building block. Project its photon-pole residue onto an auxiliary massless fermion pair to obtain an emission factor. In the model ordering e, E, E, e, the four bracket products over s12 are multiplied by −2e². If auxiliary leg 1 contributes its square spinor and leg 2 its angle spinor, only <24>[13] and <23>[14] survive. On the branch with proportional square spinors, divide by the auxiliary three-point amplitude. For external charged slots a,b and photon k the surviving factor is

```
−sqrt(2) e ( <r b>[k a] + <r a>[k b] ) / <r k>.
```

The other photon helicity interchanges angle and square brackets. These two terms and their relative sign follow from the on-shell four-fermion residue. Their common sign can be checked on the original five-point charged residues. Both helicities passed all eight five-point physical residues in this convention. The full seven-point candidates sew two four-fermion amplitudes and one emission factor across their massive spin indices. All emissions use the same reference, formed from the momenta of the first two charged legs and the spinor of the last photon. Each resulting rational continuation is checked away from its defining cuts. In particular, simply averaging all massive cuts with weight 1/2 was ruled out by an exact residue counterexample.

Prepare an isolated set of model files. Its lower table prefers the checked physical representation, taking a checked alternate representation only for entries that are pending. The input model for the charged sewings contains the four-fermion amplitude and the two helicity projections of its photon residue. No Feynman inputs enter this step.

```sh
python3 tests/checks/reconstruction-block-inputs.py . tests/results/charged-input
cmake --build tests/results/reconstruction --target hepcat-reconstruct-charged
tests/results/reconstruction/hepcat-reconstruct-charged tests/results/charged-input tests/results/six-fermion-plus.shared 100000 e E e E e E A.+
```

The driver writes the shared expression only after all intrinsic checks and signed comparisons pass, and verifies that the model parser recovers the expression. Higher-point benchmarks obtained from previously withdrawn forms do not validate the constructive method.

## Four charged pairs

The 216 sewings of three four-fermion amplitudes passed all 82 physical residues using the newly reconstructed six-fermion, one-photon rows on the two-particle photon poles. Spurious-pole, reference and high-energy checks passed as well. At 100,000 signed Feynman comparisons, the maximum raw relative discrepancy was 2.82815e-7. All 23 precision replays passed with maximum relative discrepancy 4.79146e-42. Both QED pole-preference catalogs contain this physical-pole expression.

The two printed contributions use 4 and 8 spinor monomials before their stated exchanges. Their signed permutation expansion matches all 110,592 monomials under 1,728 propagator products, using chain reversal and complementary momentum sums. Reproduce this check from the repository root with `python3 tests/benchmarks/publication-qed/check-four-pair-spinors.py models/amps4.mdl`. This is an exact check of the printed algebra against the constructive expression. The comparison with the independent Feynman amplitude is numerical.

## Three charged pairs and three photons

The nine-point candidates sew two complete four-fermion amplitudes and three projections of the photon residue. There are nine ways to place the two four-fermion amplitudes across a charged cut. Inserting the three labeled photons gives 7, 8 and 9 successive choices. This yields 4,536 sewings per helicity assignment. The constructive driver checks the sign of the printed spinor expression independently on every sewing. It groups the terms under electron, positron and equal-helicity photon permutations and writes the literal elementary spinor expression for each representative.

| Photon helicities | Representatives | Signed points per reference prescription | Maximum relative discrepancy with sampled references | Maximum with printed references | 160-bit candidate replays |
| --- | ---: | ---: | ---: | ---: | --- |
| +++ | 45 | 1000 | 2.47605e-8 | 1.76546e-7 | One, giving 1.77336e-12 |
| ++- | 127 | 1000 | 1.67700e-9 | 1.22379e-9 | None |

The same 1,000 draws, starting at seed 20261124, were used for both reference prescriptions. The signed comparison uses an independent numerical Feynman evaluation. In the single replay, the constructive spinor sum uses 160-bit arithmetic and the Feynman reference retains its native precision. These candidates have yet to pass the full set of nine-point residue tests. CalcHEP and MadGraph have not been rerun for these expressions.

From the repository root, prepare the charged inputs as above. The output for a new construction must be a fresh directory.

```sh
cmake --build tests/results/reconstruction --target hepcat-three-pair-photon-sewings hepcat-check-three-pair-photon-sewings
tests/results/reconstruction/hepcat-three-pair-photon-sewings tests/results/charged-input/charged-blocks tests/results/nine-ppm e E e E e E A.+ A.+ A.-
tests/results/reconstruction/hepcat-check-three-pair-photon-sewings models tests/results/nine-ppm 1000 20261124 ++- printed
tests/results/reconstruction/hepcat-check-three-pair-photon-sewings models tests/results/nine-ppm 1000 20261124 ++- sampled
```

For three positive helicities use A.+ on all three photon legs, change ++- to +++, and use another output directory. The four charged cuts label each orbit. The files with the .permutations extension record the signed maps from its representative to each distinct sewing.

For both helicity assignments the manuscript prints the terms with four explicit powers of the electron mass, charged poles on 48, 59, 123 and 1237, and photon poles on 23 and 569. Run `python3 tests/benchmarks/publication-qed/check-nine-point-printed-numerator.py tests/results/nine-ppp tests/results/nine-ppm` to select the unique sewing by these poles and check every signed numerator monomial and denominator. There are four monomials for +++ and two for ++-.

The cut check uses exact rational coefficients in the basis 1, square root of 2, i, and i times square root of 2. For each physical pole it retains every constructive sewing containing that propagator. At a generic point on the cut, the discarded sewings are regular: their only other denominators are brackets between an external photon and the common reference. The target is the signed spin sum of two complete lower amplitudes. Each draw used for confirmation has a nonvanishing residue.

Some of the shifted seven-point four-fermion representations have reference denominators whose individual summands have different little-group weights. The null-spin sewing routine cannot directly use these representations on a cut photon. Compute the same lower amplitudes from charged sewings with a common reference, then use them in the isolated input table. Each of the following seven-point expressions is checked before it is written.

```sh
build=tests/results/reconstruction
data=tests/results/charged-input
"$build/hepcat-reconstruct-charged" "$data" tests/results/lower-ppp.shared 100000 e E E e A.+ A.+ A.+
"$build/hepcat-reconstruct-charged" "$data" tests/results/lower-ppm.shared 100000 e E E e A.+ A.+ A.-
"$build/hepcat-reconstruct-charged" "$data" tests/results/lower-pmm.shared 100000 e E E e A.+ A.- A.-
python3 tests/checks/reconstruction-block-inputs.py . tests/results/cut-input \
    --checked-row e,E,E,e,A.+,A.+,A.+ tests/results/lower-ppp.shared \
    --checked-row e,E,E,e,A.+,A.+,A.- tests/results/lower-ppm.shared \
    --checked-row e,E,E,e,A.+,A.-,A.- tests/results/lower-pmm.shared
cmake --build "$build" --target hepcat-check-three-pair-photon-residues
"$build/hepcat-check-three-pair-photon-residues" tests/results/cut-input ++- 4 1237 1278
```

For the smaller side of a cut containing three or four external legs, the candidate passed four nonzero exact draws per representative. This covers 11 inequivalent particle and helicity compositions for +++ and 17 for ++-. The following commands reproduce the representatives used.

```sh
"$build/hepcat-check-three-pair-photon-residues" tests/results/cut-input +++ 4 123 124 127 178 278 1234 1237 1247 1278 1789 2789
"$build/hepcat-check-three-pair-photon-residues" tests/results/cut-input ++- 4 123 124 127 129 178 179 278 279 1234 1237 1239 1247 1249 1278 1279 1789 2789
```

The eight-point lower amplitude with three pairs and two positive photons was reconstructed from 504 charged sewings. All 90 physical channel checks, reference independence, spurious cancellation and high-energy behavior passed. The signed Feynman comparison at 10,000 points gave a maximum relative discrepancy of 5.0779e-9. Using this lower input, the additional charged cuts listed below passed four nonzero exact draws each. The neutral two-particle cut 12 remains unchecked for both assignments, as do the charged cuts 17 and 27 for ++-.

```sh
"$build/hepcat-reconstruct-charged" tests/results/cut-input tests/results/lower-six-fermion-pp.shared 10000 e E e E e E A.+ A.+
python3 tests/checks/reconstruction-block-inputs.py . tests/results/two-leg-cut-input \
    --checked-row e,E,E,e,A.+,A.+,A.+ tests/results/lower-ppp.shared \
    --checked-row e,E,E,e,A.+,A.+,A.- tests/results/lower-ppm.shared \
    --checked-row e,E,E,e,A.+,A.-,A.- tests/results/lower-pmm.shared \
    --checked-row e,E,e,E,e,E,A.+,A.+ tests/results/lower-six-fermion-pp.shared
"$build/hepcat-check-three-pair-photon-residues" tests/results/two-leg-cut-input +++ 4 17 27
"$build/hepcat-check-three-pair-photon-residues" tests/results/two-leg-cut-input ++- 4 19 29
```

## Seven- through nine-point helicity formulas in the manuscript

The external-spinor polynomial is multilinear in the angle and square
endpoints of each photon. The typesetter factors scalar products by
distributivity, then prints the normalization and both endpoint spinors
for each helicity multiset and each pole choice. The one-negative-photon
formulas also have a direct permutation sum in ordinary brackets. Giving
every positive photon the negative photon's angle spinor as reference makes
all angle brackets between two photon endpoints vanish. This leaves four
numerator terms at seven points and five at both eight and nine points.

From the repository root, use the contracted catalog produced by
`reconstruct-contracted-catalog.py`. In the following commands, `tables`
points to that output directory and `paper` to the directory with `main.tex`.
The last two checks use SymPy and the native HEPCAT library, respectively.

```sh
bench=tests/benchmarks/publication-qed
python3 "$bench/render-higher-helicities.py" "$tables" "$paper/families"
python3 "$bench/check-higher-helicity-manuscript.py" "$paper" "$tables" \
    --expand --export-one-minus "$tables/printed"
c++ -std=c++17 -O3 -Icsource "$bench/check-higher-helicity-sums.cpp" \
    "$build/libhepcat_reduce.a" -lgmpxx -lgmp -o "$build/check-helicity-sums"
"$build/check-helicity-sums" "$tables" "$tables/printed" 512 84905911
```

Use the include and library paths from the native HEPCAT build if GMP is
installed outside the compiler's search paths. The symbolic check reads the
actual LaTeX and compares the spinor polynomials, pole products, external
permutations, couplings and helicity choices. The numerical check compares
the three one-negative permutation sums read from the manuscript and
independent transcriptions of the equal-helicity physical six-photon sum
and both seven-photon sums with the constructive polynomials.
