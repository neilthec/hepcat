# Six-point Standard Model amplitudes

The inventory contains one family for each distinct multiset of external particles connected by a tree in SM model 1. It keeps flavors and charges explicit. For each family it lists every labeled photon and gluon helicity, including assignments whose amplitude can vanish. One crossing per family specifies the two incoming particles for the numerical checks.

### Construct from the elementary SM interactions

The default sewing calculation uses only the 71 cubic interactions and
the local `hhhh` vertex in model 1. The runner checks residues against
the full lower amplitudes in model 2 and compares the signed result with
the Feynman amplitude. From the repository root, try the following example.

```sh
work=tests/results/sm-sewing
cmake -S tests/SM-6-point -B "$work/build" -DCMAKE_BUILD_TYPE=Release
cmake --build "$work/build" --target hepcat-write-sewing-model hepcat-sm-six-point
"$work/build/hepcat-sm-six-point" . "$work/neutrinos" 10000 960239 1 ne Ne nm Nm nl Nl
```

Use a new output directory for each run. To force the ordinary constructive
diagram method insert `--method diagrams` before the particle names.
No sewing flags are needed. To export a separate pair of inputs, run
`"$work/build/native/hepcat-write-sewing-model" models 1 2 "$work/inputs"`.
Insert `--sewing-model "$work/inputs"` before the particle names to use
the pair with model 2 for validation. With `--sewing-only "$work/inputs"`
the runner omits model 2. The example then reports nine skipped cuts.
The saved amplitude is identical. A result labeled `RESIDUES_SKIPPED` does
not qualify as `NATIVE_PASS`. With a supplied validation catalog the runner
also returns a nonzero status for incomplete coverage.

The staged checks below isolate the inputs in a separate directory.

### Sew with the cubic interactions and four Higgs bosons

By default, `sewing_seeds.py` copies only the model 1 inputs. The file
`amps1.mdl` contains 71 cubic interactions and the local four-Higgs
vertex. The vector terms follow from the three-point couplings. The
runner checks that these inputs produce nine local terms in total.
The directory contains no model 2 files.

Two optional controls use complete four-point amplitudes. Add `--paired`
to `sewing_seeds.py` to supply the cubic interactions and the complete
`hhhh` amplitude from model 2. Subtracting the three exchange terms
built from `hhh` then leaves the local four-Higgs interaction.

To reproduce the original fit, add `--legacy-nine` to the command for
`sewing_seeds.py` and choose a separate output directory. This fit uses
`hhhh`, `W+ W- h h`, `Z Z h h`, `W+ W- W+ W-`, `W+ W- Z Z`,
`W+ W- Z A.+`, `W+ W- Z A.-`, `W+ W- A.+ A.-` and `G.+ G.+ G.- G.-`.
All three input selections have distinct receipts. A frozen expression can
only be replayed with the same receipt.

At six points a tree can contain two separate four-point interactions.
For every set of internal lines whose endpoints do not overlap, replace each
chosen pair of cubic vertices by its local term. Remove one propagator
per replacement. If the two local terms share a photon, keep their spinor
indices open until the photon spin sum connects them. A fermion line can
also join two gluon subtrees. Each subtree needs its own complete helicity
sum before the fermion spins are contracted.

Direct sewing now shares intermediate spin sums across orderings. For
example, two orderings can put different spinor chains on one side of an
internal fermion line and the same chain on the other side. The constructor
adds the weighted contributions on the first side before contracting with
the common chain. It also collects equal open chains within one side and
caches repeated spin contractions. This uses only the products present in
the tree list, with their original relative signs, colors and propagators.
The reported number of trees still counts the labeled contributions.

The cache belongs to one bounded batch of trees at one external helicity.
Massive vectors retain their original projector order. With only bosons
on the external legs, each projected term stays separate until its remaining
factors are included. This lets the SPINAS spin sum reuse products that
depend on fewer external spins. Unpaired massless spin sums and special
gluon junctions keep their separate continuations.
The [paired benchmark](../benchmarks/benchmark-sewing-reuse.cpp) checks
these expressions against the original tree-by-tree implementation.

### Require physical poles at five and six points

The physical-only driver calls `generation::sew_matched_trees` directly.
It never selects ordinary or ordered construction as a fallback. It saves the
graph before opening the validation models. A denominator outside the set of
allowed channels stops the run. A complexity score can be deferred when a
large product is costly to expand. The pole and numerical tests still run.

From the repository root, the following example constructs five Higgs
bosons and tests the saved expression.

```sh
work=tests/results/sm-physical
python3 tests/SM-5-point/physical-inventory.py --output "$work/five.tsv"
python3 tests/SM-6-point/inventory.py --root . --output "$work/six.tsv"
python3 tests/SM-6-point/sewing_seeds.py --models models --output "$work/seeds"
cmake -S tests/SM-6-point -B "$work/build" -DCMAKE_BUILD_TYPE=Release
cmake --build "$work/build" --target hepcat-sm-physical-sewing hepcat-sm-six-validate hepcat-sm-physical-model
family=$(awk -F '\t' '$4=="h,h,h,h,h" {print $2}' "$work/five.tsv")
driver="$work/build/hepcat-sm-physical-sewing"
"$driver" . "$work/frozen" 100000 1011813 1 --method direct --seeds "$work/seeds" --freeze-only h h h h h
"$driver" . "$work/native/none" 100000 1011813 1 --method direct --seeds "$work/seeds" --audit-frozen "$work/frozen" h h h h h
```

With SPINAS, CalcHEP and MadGraph configured, compare the same graph
against the independent programs and verify their reports.

```sh
"$work/build/hepcat-sm-six-validate" . "$work/five.tsv" "$family" "$work/native" "$work/external" 100000 961813 1 5
python3 tests/SM-6-point/physical-external.py . "$work/five.tsv" "$family" "$work/native" "$work/external" 961813 5
```

At six points use six legs, the six-point inventory and a final argument
of `6` in both external commands. This requests MadGraph alone. For
massless vectors, supply every labeled helicity under its own native
subdirectory. The five-point audit uses the lower amplitudes through
four points. The six-point audit uses them through five points.

`physical-model.py` stages a complete inventory in a new directory.
It checks the graph hashes, omits exact zeros and verifies signed retrieval,
including permutations of identical particles. Use `--candidate` only for
a private table while checks are pending. Before installing a verified
table, check the native and external reports for every row and confirm
that the lower-point table used for the next audit has the same digest.
For the six-point table, add `--shared --part-bytes 48000000` to the
staging command. The writer keeps the lower amplitudes in `amps2.mdl`
and divides the new rows among numbered files such as `amps2.6.1.mdl`.
Each row stays intact. The main header gives the multiplicity, number of
files and total number of new rows. The final retrieval check reads these
files as one model. Copy all the files together and check the digests in
`model-summary.json` before publishing.
Run `python3 tests/SM-6-point/physical-model_check.py --build "$work/build"`
to test both table formats and the rejection of a sign change.

### Run the six-point calculation in stages

From the repository root, run a six-Higgs example using fresh output paths.

```sh
work=tests/results/sm6-direct
python3 tests/SM-6-point/sewing_seeds.py --models models --output "$work/seeds"
cmake -S tests/SM-6-point -B "$work/build" -DCMAKE_BUILD_TYPE=Release
cmake --build "$work/build" --target hepcat-sm-six-point hepcat-sm-six-validate
"$work/build/hepcat-sm-six-point" . "$work/frozen" 100000 961813 1 \
  --method direct --seeds "$work/seeds" --freeze-only h h h h h h
"$work/build/hepcat-sm-six-point" . "$work/audit" 100000 961813 4 \
  --method direct --seeds "$work/seeds" --audit-frozen "$work/frozen" h h h h h h
```

The first invocation saves the complete spinor expression in `amplitude.expr`
before opening any validation model. The second checks that expression
against the physical residues (including five-point inputs), high-energy and
reference tests and the signed Feynman amplitude. Neither invocation calls
six-point completion. Use `--screen-frozen` in place of `--audit-frozen` to
look for a counterexample at 256 points. Only a full audit can earn
`NATIVE_PASS`.

For a cluster run, `direct-campaign.py init` records the manifest, model and
executable checksums and assigns reproducible seeds. Run `direct-array.slurm`
with `probe` and then `audit` for each shard. The full audit includes frozen
cases with a failed screen. After a family passes all its native audits,
`direct-external.py run` compares those same saved graphs with MadGraph.
It checks each labeled photon and gluon helicity assignment and the full
polarization sum, using zero widths and 100,000 phase-space points per row.
Use `direct-campaign.py summary` and `direct-external.py status` with
`--work` pointing at the campaign directory to inspect the separate outcomes.

The six-point campaign requires the native and MadGraph checks. For an
additional independent polarization sum, add `--with-calchep` when claiming a
ready family. For example, on a compute node with the tools installed, run

```sh
python3 tests/SM-6-point/direct-external.py run --work "$work" --family "$family" --with-calchep
```

The validator records a deliberately omitted CalcHEP comparison as
`SKIPPED`. A run that requests both engines must produce both reports.
Existing combined reports keep their original checks and outlier evidence.
The four- and five-point comparisons still require both programs.

CalcHEP writes symbolic archives during matrix generation. For large
processes these can fill a compute node's local disk before compilation
starts. Set `HEPCAT_CALCHEP_TMPDIR` to an existing writable directory on
a larger filesystem to place the private CalcHEP workspaces there, including
those used for precision replays. Use an absolute path containing only
letters, digits, underscores, periods, hyphens and slashes. The default is
`/tmp`. The generated SPINAS project still uses `HEPCAT_TMPDIR`.

For a large CalcHEP replay, the default 30-minute allowance renews when
the symbolic output, compiled objects or numerical table grow during capture.
For the two precision controls, HEPCAT compiles large matrices in groups
of at most 64 C files, targeting 16 MB of source per group. Each completed
group starts a fresh compiler allowance. The common-kinematics replay
reuses the unchanged objects and recompiles only the instrumented `sqme.c`.
The numerical comparisons renew their allowance as their output tables
grow. A stalled replay retains the original outliers.
An explicit `calchep-precision.py --timeout` still sets a single
time limit for the entire replay. The point count, precision checks and
acceptance thresholds are unchanged.

On Linux x86-64, a generated CalcHEP matrix can exceed the signed 32-bit
address range of the default compiler and linker. If its build log reports
`relocation truncated to fit` or a PLT offset overflow, set
`HEPCAT_CALCHEP_LARGE_MATRIX=1` for the retry. This selects the GCC large
code model for the private matrix library and its precision replays. The
standalone programs and the installed CalcHEP files keep their usual settings.

Rounding can affect a small helicity amplitude or a cancellation in a
massive-vector amplitude. If a discrepancy persists after replaying
MadGraph at 113 bits, HEPCAT can reconstruct the same center-of-mass
point on shell. With massive legs it keeps the beam momentum, balances
the final three-momentum and rescales all outgoing three-momenta together
to conserve energy. With all legs massless it keeps the beam energy.
A component change greater than 16 times binary64 machine epsilon times
the larger beam energy invalidates the replay.

If a nonzero helicity row or the complete sum still disagrees, the
native exporter can rebuild the same SPINAS process with GNU binary128
arithmetic. Both calculations then use identical on-shell momenta at
the flagged points. Each fixed row keeps its massless helicities and
sums every massive spin state. The tolerances stay fixed. This step
requires the SPINAS sources, GNU C++ with libquadmath and GNU Fortran.
Set `HEPCAT_QUADMATH_CXX` to select a compatible C++ compiler.

In `madgraph-comparison.json`, `ReferenceChartComparison` retains the
comparison before this last step. `ChartMismatchPoints` lists the original
point numbers for each row. `MatchedBinary128` records the old and new
HEPCAT values and the independent MadGraph result. The receipt check
requires every flagged row and point to be accounted for, including the
first failure, and preserves passing rows. An unresolved discrepancy
leaves the family incomplete.

For a long MadGraph replay, the same exported validator can run disjoint
ranges of one seeded sample. Keep the command, log, JSON report and
`madevent-config.json` for each range. Pass the ordered list of
`(directory, point_offset, count)` tuples from the run receipts to
`verify_madgraph_ranges` in `verify-external.py`. For example, a run with
`--point-offset 10000 --points 10000` covers points 10001 through 20000.
The verifier checks the original point numbers in each precision report
and requires contiguous coverage of the full sample with the same seed and
configuration. Check the recorded executable and input hashes as well.

To recheck a failed family after a compiled exporter fix, build the new
`hepcat-sm-six-validate` separately. On a compute node run

```sh
python3 tests/SM-6-point/direct-external.py retry --work "$work" --family "$family" \
  --validator "$new_build/hepcat-sm-six-validate" --workers 2
```

The retry uses the original saved expressions, seed, runtime templates,
models and checks. Other workers keep using their original executable.
The retry records the new binary's checksum and keeps the original reports.
Only a fully verified pass replaces the failed outcome. Use a new campaign
if the fix requires different runtime templates or models.

For families still waiting for their first comparison, use
`run --work "$work" --validator "$new_build/hepcat-sm-six-validate"`.
Add `--family "$family"` to reserve a larger allocation for a single ready
family. The worker honors the same locks as the original pool. It records
the executable checksum and skips completed work. A failed comparison
stays available for inspection until an explicit retry.

To test all three input selections and the original fit's sensitivity to each
omitted row, enable CMake testing and run

```sh
cmake --build "$work/build" --target test_four_point_sewing
python3 tests/SM-6-point/sewing_seeds_check.py --root . \
  --binary "$work/build/native/test_four_point_sewing" --omit-each
```

The signed checks first run with model 1 alone and then with the two
paired controls. Each omission trial removes one row from a
temporary copy of the original nine-amplitude model. It appends one and
then two Higgs bosons to the omitted process, or a positive and then a
negative gluon for the four-gluon input. The five-point control looks for
a signed difference from model 2. The six-point control requires a signed
counterexample from the independent Feynman calculation. These tests measure
the dependence on each row of that original fit.

For a full check of any one process, including its physical residues and
100,000 signed Feynman comparisons, use the new seed directory. For
example, test the four-point `hhZZ` amplitude and then two internal `Z`
lines with the same Higgs pair.

```sh
test_sewing="$work/build/native/test_four_point_sewing"
"$test_sewing" . --seed-models "$work/seeds" --validate h h Z Z
"$test_sewing" . --seed-models "$work/seeds" --validate ne Ne nm Nm h h
```

This check accepts four through seven external legs. The lower amplitudes
enter only after sewing. Use a separate run for MadGraph.

### Compare sewing with ordinary construction

`compare-sewing.py` runs both forced methods in separate processes on the same
node, with identical models, worker counts, phase-space points and seeds.
Each successful run must pass the native checks and the signed comparison
against independently generated Feynman amplitudes. CalcHEP and MadGraph
comparisons use the separate family validator below.

To run just the charm pair with four gluons, use the six-point executable
from the repository root. The output directory must be new.

```sh
tests/results/sm-six-point/build/hepcat-sm-six-point . tests/results/charm-four-gluons \
  100000 863794 4 --method sewing c C G.- G.- G.+ G.-
```

The constructor can sew the complete lower amplitudes using a common
massless-vector shift. Look for `/MasslessVectorContour` in
`construction.txt`. The saved `amplitude.expr` contains the full expression.
The driver calls `result.complexity()` on the saved result. When a final
product is too large to expand in memory, the scorer can merge its terms
in order, combining equal monomials across the whole sum before assigning
their weights. In [the alternating gluon case](../benchmarks/data/sm-model-sewing/massless-vectors/README.md#alternating-gluon-helicities)
the archived expression scores 46,390,878. A fresh run reduces a four-point
factor and scores 12,683,698. If the input polynomials or the work required still
exceed the limits, the report records the reason and leaf count, and the
numeric score stays blank. Only a completed construction with all the
required signed checks can receive `NATIVE_PASS`.

For a check of a local four-vector term inside a larger amplitude, run

```sh
tests/results/sm-six-point/build/hepcat-sm-six-point . tests/results/bBZWtB \
  100000 864563 4 --method sewing b B Z W- t B
```

Look for `+VectorContact+ResidueCompletion` in `construction.txt`. The
constructor fits the missing term to the lower amplitudes on the physical
poles. The signed Feynman comparison takes place separately. At this seed
the resulting expression scored 1,507,036 and passed all 27 physical poles
and both 100,000-point comparisons in `validation.txt`.

For a paired comparison, run both constructors on the same manifest entry.

```sh
work=tests/results/sm-sewing-comparison
driver=tests/SM-6-point/compare-sewing.py
python3 "$driver" manifest --scope pilot --output "$work/pilot.tsv"
python3 "$driver" run --manifest "$work/pilot.tsv" --index 0 \
  --root . --binary tests/results/sm-six-point/build/hepcat-sm-six-point --output "$work" \
  --points 100000 --workers 1 --timeout 3600
python3 "$driver" summarize --output "$work" --manifest "$work/pilot.tsv"
```

Pilot indices 0 to 13 span four, five and six legs. On Slurm,
`compare-sewing.slurm` runs a chunk of consecutive indices per array task.
Its header includes a submission example.

By default `--timeout` covers construction and signed validation together.
For expensive validation, `--timeout 900 --validation-timeout 3600` allows
900 seconds for construction, then a fresh hour from the native
`before-validation.txt` marker for the signed checks. Pass the validation
seconds as the optional seventh argument to the Slurm script. Allocate
enough Slurm wall time for both methods in every row. A timed-out receipt
includes its phase, elapsed time and the child's exit status. It also retains
the construction time and peak memory when validation had started.
Use one worker for comparable speed and memory measurements. A multiworker
retry can finish an expensive validation sooner. Keep that result in a
separate output directory and compare timing within the same worker count.

Use `--scope all --legs 4 5 6` for all
model-connected families and every labeled massless-vector helicity.
`run` requires a fresh output directory for each case and method.
`measurements.tsv` includes failures, unresolved cases and timeouts.
`ratios.tsv` compares pairs that both passed. With a manifest,
`coverage.tsv` counts successful, unsuccessful and missing measurements
for each method by sector and multiplicity. Its medians use paired,
successful runs. Construction time starts after
loading the models and ends at entry to final validation. Construction peak
RSS is the operating system's process high-water mark at that point and
includes the resident models. Overall process peak RSS also covers validation
and saving the expression. Memory values are bytes.

To compare a signed family with MadGraph at fresh kinematic points, set
the external-tool variables described below and run the validator on the
saved expressions.

```sh
python3 "$driver" external --manifest "$work/pilot.tsv" --index 11 --root . \
  --binary tests/results/sm-six-point/build/hepcat-sm-six-validate \
  --output "$work" --points 100000 --method sewing
```

Pilot index 11 is the three-neutrino-pair amplitude and index 12 replaces
the third pair with taus. For a family with external photons or gluons,
first construct every labeled helicity in the same manifest. MadGraph checks
the fixed-helicity results and their sum. Add `--with-calchep` to include
CalcHEP at six points in this command or in `external-sectors.py`.

For a control in every sector, generate a separate full manifest per
multiplicity, run its paired comparisons, then call `external-sectors.py`
with `--sector-index` counting from zero in that manifest. Supply the same
`--root`, `--manifest`, `--binary` and `--output` as for the external
command above. The script selects the middle complete, signed-passing family
in each sector's inventory order and records the selection and engine
outcome under `external-sectors/`. A sector without a complete signed
family receives an explicit status.

To use these signed six-point amplitudes in an existing production campaign,
run `adopt-sewing.py --work PRODUCTION --root COMPARISON_CHECKOUT --binary
COMPARISON_BINARY --manifest COMPARISON.tsv --output PAIRED_RESULTS`.
For a family completed by timeout retries, also supply
`--recovery RETRY_BINARY RETRY_DIRECTORY` for each recovery campaign.
The importer checks the original seed and model signature for each recovered
helicity and records the binary that produced its validated expression.
Supply the exact comparison executable and frozen checkout. The importer
checks the model fingerprints and the 100,000-point signed results for every
helicity before filling missing production rows under the family's lock.
Existing passing production results take precedence. Add `--external` to
run the external checks selected for the production campaign.
Use `--sector` or `--family` to limit the import.

From the HEPCAT repository root, generate the manifest, check its coverage against the matched Feynman model, and build the two drivers.

```sh
python3 tests/SM-6-point/inventory.py --output tests/results/sm-six-point/inventory.tsv
python3 tests/SM-6-point/inventory_check.py
cmake -S tests/SM-6-point -B tests/results/sm-six-point/build -DCMAKE_BUILD_TYPE=Release
cmake --build tests/results/sm-six-point/build --parallel 4 --target hepcat-sm-six-point hepcat-sm-six-validate
```

Set `HEPCAT_SPINAS_DIR` and `HEPCAT_MADGRAPH_DIR` to the installed packages. Set `HEPCAT_CALCHEP_DIR` when including CalcHEP. The native Feynman validation always uses the bundled model files and needs no CalcHEP installation. Use a double-precision SPINAS build for comparisons on common double-precision momenta. The signed constructive calculation has its own precision. Use a compute-node scratch directory for `HEPCAT_TMPDIR` and a shared directory for the campaign. From the `factorization` branch on a Slurm login node, run

```sh
work=tests/results/sm-six-catalog
build=tests/results/sm-six-point/build
python3 tests/SM-6-point/campaign.py start --work "$work" \
  --manifest tests/results/sm-six-point/inventory.tsv \
  --native "$build/hepcat-sm-six-point" --external "$build/hepcat-sm-six-validate" \
  --pool --parallel 16 --cpus 2 --chunk 8
python3 "$work/pool/tools/pool.py" status --work "$work"
```

The signed check compares each constructed helicity amplitude with the built-in Feynman calculation. Once all helicities are available, MadGraph checks each photon and gluon helicity assignment and their sum. Add `--with-calchep` to `campaign.py start` to include the CalcHEP sum for the whole campaign. Each comparison requires 100,000 phase-space points. A CalcHEP precision replay keeps the original outliers and reports whether every one agreed at higher precision.

The pool draws families from all sectors in turn. Here Slurm can run 16 families at once with two CPUs each. Each lane queues up to eight array tasks with one running at a time. A fresh task gets the full requested wall time. While one family is slow, other lanes keep drawing new families. Use a concurrency appropriate for your cluster. The status table counts families with complete signed checks and families that also passed the selected external checks. Each family keeps its expressions, inputs, seed and reports under `$work/sectors`.

To move an existing sector-by-sector campaign to the pool, run `python3 tests/SM-6-point/pool.py start --work "$work" --parallel 16 --chunk 8`. Each active original worker keeps a slot until it finishes. Its family is excluded from the new queue. Prior failed families are listed in `$work/pool/deferred.json`. If a worker disappears mid-calculation, its assignment and available Slurm exit record remain available in `$work/pool`. An interrupted assignment needs verification. To stop new work, create `$work/STOP`. After removing it, run `pool.py resume --work "$work"`. Once all workers have finished, use `pool.py retry --work "$work"` to revisit outstanding families with the same frozen binaries and models. A change to the frozen models requires a new campaign directory. To try a revised constructor with the original model files and engine configuration, use the versioned procedure below.

For a symbolic transverse run, set `HEPCAT_TRANSVERSE_OUTPUT` to a new file path before invoking the native `test_transverse_expression` executable. It writes the ordered external particles, masses and exact expression, storing each common subexpression once. The runner checks that the saved expression reads back identically before the independent signed comparison. Read the final status from the run log. The file contains a candidate even when a subsequent validation fails. To load it in C++, use `sm_catalog::read_expression(stream, arena)` from `expression-archive.hpp`, then construct `amp_expression(arena, saved.root, saved.masses)`.

### Retrying a family with a revised constructor

For an ordinary versus sewing comparison, `recover-timeouts.py` can retry just the method that timed out. Choose `validation` for a completed construction whose signed tests ran out of time, or `construction` for an unfinished formula. Run from the repository root. The new plan and output directory keep the original timing measurements available.

```sh
python3 tests/SM-6-point/recover-timeouts.py plan --manifest "$manifest" --previous "$comparison" \
  --phase validation --tickets "$work/validation-retries.tsv"
python3 tests/SM-6-point/recover-timeouts.py run --root . --binary "$binary" --previous "$comparison" \
  --tickets "$work/validation-retries.tsv" --ticket 0 --output "$work/retries" --workers 4 --timeout 6600
```

Each numbered ticket retains the original helicities, phase-space points and seed. The budget in seconds covers the whole retry. A timed-out run may have to regenerate its expression before it can repeat the signed check. To use a corrected constructor, supply its path as `--binary` and the original executable as `--original-binary`. The runner verifies the original model signature and records both input signatures. Use `--exclude-plan` when scheduling more batches to skip tickets already issued. Report timings for different worker counts or revisions separately.

From the factorization checkout on the login node, run the first command to archive the committed C++ sources. Use its full commit ID for the remaining commands. Run the build and the family retry inside Slurm allocations. Both preserve the model files from the original campaign. The retry retains the previous attempt, records the revision and binary digest, and reuses completed comparisons only for the same signed expressions.

```sh
python3 tests/SM-6-point/revision.py prepare --work "$work" --revision HEAD
python3 tests/SM-6-point/revision.py build --work "$work" --revision "$revision" --workers 2
python3 tests/SM-6-point/revision.py retry --work "$work" --revision "$revision" --family "$family" --workers 2
```

To use this binary for subsequent jobs in a sector, run `revision.py activate --work "$work" --revision "$revision" --sector MassiveElectroweak`. Already running families keep their pinned constructor. A targeted retry accepts `--native-stage` to record only signed validation first. Separately generated external receipts can then be imported with `revision.py adopt --work "$work" --external-input FILE`. The input record must identify the frozen snapshot, external executable, seed, family and exact expression digests used by the external run. The importer checks the signed amplitudes, verifies all 100,000 comparisons per engine and required precision replays, and saves the source record with the result.

### Independent checks of a numerical transverse reconstruction

For fully massive, color-singlet boson processes whose all-line transverse shift has a vanishing boundary, the numerical evaluator can be checked before an explicit spinor formula is available. Each native phase point is evaluated in three coherent spin states per vector. Inverting their quadratic spinor polynomials gives every individual massive helicity including the longitudinal polarization. The external programs receive the positive-energy crossed momenta. MadGraph checks each helicity and its exhaustive sum. CalcHEP checks the spin sum with its initial average and final identical-particle factors. Both references disable widths.

From the repository root, build the tools and freeze a small independent sample as follows, using an empty output directory.

```sh
work=tests/results/transverse-check
build=tests/results/sm-six-point/build
cmake -S tests/SM-6-point -B "$build" -DCMAKE_BUILD_TYPE=Release -DCALCHEP_ROOT="$HEPCAT_CALCHEP_DIR"
cmake --build "$build" --parallel 2 --target hepcat-sm-six-predict-transverse hepcat-sm-six-replay-transverse hepcat-sm-six-transverse-ch
"$build/hepcat-sm-six-predict-transverse" . "$work/frozen" 4 2227 5491 2 W+ W- Z h h h
python3 tests/SM-6-point/compare-transverse.py . "$work/frozen" "$HEPCAT_MADGRAPH_DIR" "$work/madgraph" \
  --replay "$build/hepcat-sm-six-replay-transverse"
"$build/hepcat-sm-six-transverse-ch" "$PWD/tests/reference-models/calchep" "$HEPCAT_CALCHEP_DIR" "$PWD/$work/frozen" "$PWD/$work/reference" feynman
```

The frozen directory contains the individual squared amplitudes in `fixed.tsv`, positive-energy momenta in `points.tsv`, and the CalcHEP sum in `ch.tsv`. `external-report.json` reports the MadGraph coverage. `spin-sums.csv.gz` gives the normalized constructive sum used with CalcHEP. `external-residuals.tsv` retains the native results when the relative discrepancy exceeds the tolerance. MadGraph can replay its independent generated matrix at 113 bits. Remaining discrepancies are reevaluated with HEPCAT at 160 bits and MadGraph at the same conserved phase point with matched electroweak input precision. The original matrix elements, residuals and seeds remain available.

For a parallel run, `transverse-shard.py` validates a contiguous seed range and retains the compressed spin sums, input hashes and reports. Its `--help` lists the required paths. On Linux, prepare a reusable CalcHEP matrix with the last command above. Inside the new reference directory run `tar -czf sources.tgz sources`, `sha256sum native.so parameters.csv cache.tsv sources.tgz > sha256`, and `echo COMPLETE > READY`. Compare each frozen shard with `python3 tests/SM-6-point/compare-transverse-ch.py . "$HEPCAT_CALCHEP_DIR" "$work/reference" SHARD_DIRECTORY`. It records the raw CalcHEP results for discrepancies and recompiles the same symbolic program with GNU binary128 for precision replay.

### Comparing physical expressions before updating the catalog

Keep the validated graphs in place until the new catalog passes retrieval.
Use the native targets `hepcat-sm-compact-model` and `hepcat-sm-compact-six`
to compare available expressions. Both check the external order and masses
and reject any candidate with a nonphysical denominator. Rank by the
HEPCAT complexity score and break ties by leaf count. For the four- and
five-point comparison, use leaf count alone if either expression exceeds
the scoring budget. A proposed change must agree at 64 signed spin and
color samples with model-consistent parameter values. This comparison
checks a change of representation. It does not replace the original
100,000-point independent validations.

For the five-point comparison, use the model directories from commits
`943e6e0` and `e6e2dbe`, in that order. The selector checks both input
hashes, all 1,775 nonzero four- and five-point representatives, and the
comparison results before writing a new file.

```sh
"$build/hepcat-sm-compact-model" "$base/models" "$earlier/models" > "$work/forms.tsv"
python3 tests/SM-6-point/select-compact.py "$base/models/amps2.mdl" \
    "$earlier/models/amps2.mdl" "$work/compact.mdl" "$work/forms.tsv"
```

In that comparison the four-point table was unchanged. Of the 1,418 five-point representatives,
1,300 have a lower score, three are smaller at equal score and four were
selected by leaf count alone. The other 111 retained the physical form.

For six points, pass a models directory, a tab-separated file with columns
`case`, `legs`, `graph`, `path_to_plain` and a fresh output directory to
`hepcat-sm-compact-six`. Use comma-separated ordered legs, the frozen
graph and the file containing the candidate's native `str()`. Record the
signed and external reports for the original graph and retain the separate
comparison output. Only rows marked `SELECTED` produce candidate archives.
For repeated photon or gluon species, keep one physical representative per
multiset and check retrieval against every labeled state.

The six-point catalog starts from 6,168 frozen sewing results. The signed
Feynman checks used 100,000 points per assignment. The MadGraph checks used
100,000 points per family for each exported helicity and the polarization
sum. CalcHEP is optional at this multiplicity.

The first comparison of physical forms improved 848 representatives. Of these,
847 have a lower complexity score and one has fewer leaves at equal score.
Each replacement was checked against its original signed expression at
64 additional points. The 100,000-point tests apply to the original
expressions. The model writer also read the original five parts together and
retrieved all 6,168 labeled assignments. In that run, 5,296 matched
directly after canonicalization and 872 required signed comparisons at
eight points after relabeling.

### Compact SM catalog after the conserved-current reduction

The next comparison started from the catalog at `a9c9fe0`. It considered
the existing physical expressions, reductions of the saved sewing results,
and independently simplified spinor formulas. For identical photons and
gluons the comparison included other labelings of the same helicity multiset.
Keep the lower complexity score, then the lower leaf count on a tie. Keep
the existing expression if neither improves. For four very large vector
expressions the complexity expansion exceeded the limit, so only the leaf
count was used.

| Points | Entries | Lower score | Fewer leaves at equal score | Leaves only | Unchanged |
| --- | ---: | ---: | ---: | ---: | ---: |
| 4 | 357 | 69 | 191 | 0 | 97 |
| 5 | 1,418 | 572 | 389 | 0 | 457 |
| 6 | 5,235 | 4,647 | 563 | 4 | 21 |

That reduction preserved the original nine sewing flags and 71 cubic rows. The native
reader reproduced all 7,010 selected expressions after canonicalization,
with no nonphysical denominators. The six-point table now takes four parts.
The two higher-multiplicity samples are outside this model.

For signed checks of different SM expressions use the parameter bindings
from `high_energy_parameter_points` as in `compact-model.cpp`. In particular,
varying the two weak boson masses and the weak mixing angle independently
can invalidate an otherwise correct identity. Readback against the previous
four- and five-point representatives and all 1,586 original five-point
helicity assignments gave 566 exact matches and 2,795 signed matches at
64 points each with the model relations imposed. The Wolfram catalog test
binds the original signed notebook products and their flavor maps to the
new ordered products. It no longer assumes that two equivalent expressions
must have the same syntax or even the same order of legs.

At six points the original 6,168 labeled assignments gave 14 direct matches
and 6,154 signed matches at eight points each. For new reductions we also
compared the candidate with its own input at 64 points before export.
Independently simplified candidates were checked at 128 points.
The large independent comparisons above still refer to the original
constructions. The shorter expressions have separate identity checks.
