# Seven-point Standard Model sewing checks

The sample contains 100 different external particle multisets in all 15
sectors of the SM tree inventory. Keeping all labeled photon and gluon
helicities gives 370 expressions, including possible exact zeros. The
selection covers three generations, charged and neutral currents, massive
vectors, identical fermions, gluon self-interactions and mixed radiation.
The sample deliberately includes the seven-gluon process. Its 128 labeled
helicities make up a large fraction of the work. Do not extrapolate a total
cost for the seven-point SM from this sample.

## Generate the full seven-point inventory

Run from the HEPCAT root.

```sh
work=tests/results/sm-seven
mkdir -p "$work"
python3 tests/SM-7-point/sample.py --all --output "$work/families.tsv" --inventory "$work/states.tsv"
python3 -B tests/SM-7-point/inventory_check.py
```

With the SM model in this checkout there are 8,848 families and 21,705 labeled
states. The first 100 family indices, particle orderings and seeds are the
ones in the original sample. The full state list uses the same ordering as
the C++ driver. Keep all helicities, including the two all-alike gluon states
with no cubic tree. The inventory test compares the multisets against an
independent enumeration in the validation model. Only the constructive
model supplies the list used for sewing.

Apply the checks below to every family. Keep the pole, residue, signed and
MadGraph results separate. When the jobs construct independently, check
the graph hashes for each labeled state against the same restricted input
manifest before combining results. A failed, skipped or incomplete job
does not count as a successful comparison.

## Construct one family

Run from the repository root. Use the same C++17, GMP, SPINAS and MadGraph
installations as for [six points](../SM-6-point/README.md). Set
`HEPCAT_SPINAS_DIR` and `HEPCAT_MADGRAPH_DIR` if those checkouts are not
siblings of HEPCAT. Use a fresh output directory for each run.

```sh
work=tests/results/sm-seven
cmake -S tests/SM-7-point -B "$work/build" -DCMAKE_BUILD_TYPE=Release
cmake --build "$work/build" --parallel 4
python3 tests/SM-7-point/sample.py --output "$work/sample.tsv" --inventory "$work/states.tsv"
python3 tests/SM-6-point/sewing_seeds.py --models models --output "$work/seeds"
"$work/build/hepcat-sm-seven-point" . "$work/seeds" "$work/h7" 100000 7121501 4 h h h h h h h
python3 tests/SM-7-point/verify.py --signed "$work/h7" --mg "$work/h7" \
    --legs h h h h h h h --points 100000 --seed 7121501
```

For any other row, use the seven particles from the `legs` column and the
seed 7121500 plus the row index. All momenta are incoming. For numerical
scattering the first two particles enter and the other five are crossed.
Write A and G without helicities. The driver expands both helicities of
each external photon and gluon, with the first vector occupying bit zero.

On a compute node with enough memory, set `CMAKE_BUILD_PARALLEL_LEVEL`
before starting the driver to compile independent parts of large exports
in parallel. The binary128 SPINAS replay uses the same partition and up
to eight compiler workers. Leave this variable unset on a small machine
to compile the replay serially. The numerical worker count is separate.

For large MadGraph comparisons on Linux, check the stack available to
each numerical worker. With `ulimit -s unlimited`, we measured only 2 MiB
per worker. A spin sum can fall back to evaluating an individual spin
state when terms nearly cancel. In one unoptimized export that call alone
required over 4 MiB. The comparison could therefore run for many points
before crashing. In the batch shell, if the hard limit permits it, run
`ulimit -Ss 131072` before starting the driver to give each worker
128 MiB of stack. Repeat an interrupted comparison from the original
seed and verify the expression hashes and full point count.

HEPCAT uses only model 1, with the 71 cubic interactions and the local
`hhhh` vertex. For the controls with one or nine complete amplitudes,
use `--paired` or `--legacy-nine` with `sewing_seeds.py` in a separate
directory. Verification requires the signed and MadGraph
calculations to use identical sewing inputs.
It writes each expression before opening any validation model. The driver
never adds these expressions to an amplitude table. For a quick construction
run, append `--freeze-only`. After installing the six-point catalog, run
`"$work/build/hepcat-sm-seven-poles" models "$work/h7"` to check each
denominator against the allowed factorization channels. This additional
test checks pole locations. It does not measure residues.

### Check factorization against model 2

The residue test uses the complete lower amplitudes through six points.
Run it on the **same archive** used for the independent comparisons.
For the seven-Higgs example, run

```sh
"$work/build/hepcat-sm-seven-residues" models "$work/h7" "$work/cuts" 7121501 4
```

The default is to check every labeled helicity. To split a large family
across jobs, append a single zero-based state index and give each job a
fresh output directory. Check that the combined reports cover every
state. Each state's `validation.txt` gives the number of samples on each
physical pole and in the fixed-angle high-energy test. A zero-sample
factorization inventory row means there was no exchange channel to
sample. The 100,000 generic points here check numerical finiteness.
The signed and MadGraph comparisons below test agreement independently.

## Independent checks

The default run compares the signed amplitude with the built-in Feynman
reference and exports the frozen expressions to SPINAS for a separate
MadGraph check at matching masses and zero widths. The latter checks every
photon and gluon helicity configuration and their sum, summing the massive
spin states and colors in each configuration. There is no CalcHEP executable
requirement at seven points.

For parallel jobs, use `--signed-only` and `--mg-only` with separate output
directories. The former also accepts `--state N`. Give all signed directories
to `verify.py --signed` and the MadGraph directory to `--mg`. The verifier
matches the archived expressions by helicity and SHA-256, checks species,
crossing, widths, point counts and numerical residuals, and rejects missing
or repeated states. Keep the reports and expressions after verification.
The generated `project` directory can then be removed.

The worker count also applies to higher-precision MadGraph comparisons.
Each worker uses a separate copy of the reference library and the same
portion of the seeded sample on every full pass. A selective replay can use
fewer workers when only a few points need checking. The report keeps the
original differences and identifies each point rechecked at higher precision.

For seven gluons the symbolic reference can require tens of GB per
helicity. The separate `hepcat-sm-seven-gluon` validator contracts the
reference model's gluon and contact rules numerically using the same
external momenta and colors. First compare it with the ordinary evaluator
for all four- and five-gluon helicities. Then use only frozen graphs as
inputs. The optional last argument selects a single helicity.

```sh
"$work/build/hepcat-sm-seven-gluon" . --cross-check 128 7121510
"$work/build/hepcat-sm-seven-point" . "$work/seeds" "$work/g7" 100000 7121510 4 \
    G G G G G G G --mg-only
"$work/build/hepcat-sm-seven-gluon" . "$work/g7/expressions" 100000 7121510 > "$work/g7/signed.tsv"
python3 tests/SM-7-point/verify.py --signed "$work/g7" --mg "$work/g7" \
    --legs G G G G G G G --points 100000 --seed 7121510
```

The gluon validator preserves raw roundoff residuals and replays outliers
at higher precision. For an exact zero, cancellation in the independent
reference is checked against its numerical roundoff bound. A color draw
with no supported exchange is still included.

### Test the individual sewings in the compact gluon cases

For two or five negative helicities among seven gluons, the standard
driver can use the Parke-Taylor formula. Test these 42 assignments again
with `--explicit-trees` to disable the formula and the grouping of trees.
For example, state 3 gives `--+++++`. This is a separate comparison, with
a different expression archive.

```sh
j=3
out="$work/direct-$j"
"$work/build/hepcat-sm-seven-point" . "$work/seeds" "$out" 100000 7121510 1 \
    G G G G G G G --freeze-only --explicit-trees --state "$j"
"$work/build/hepcat-sm-seven-gluon" . "$out/expressions" 100000 7121510 "$j" > "$out/signed.tsv"
```

Repeat for the state numbers from 0 to 127 with two or five set bits.
The `explicit-trees` file in each output directory identifies the direct
calculation. Keep these reports separate from the MadGraph and residue
checks on the optimized expressions.
