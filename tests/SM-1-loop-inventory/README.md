# Model 1 at one loop, two through four particles

This inventory answers which amplitudes must be checked. It counts possible
products of the elementary spinor amplitudes before their spin and color
contractions, loop integration and renormalization. A nonempty list can sum
to zero. A successful inventory test certifies **enumeration only**.

## Reproduce the inventory

From the checkout root, use a C++17 compiler and the
[native build dependencies](../../csource/README.md).

```sh
b=tests/results/loop-build
out=tests/results/sm-loop-inventory
cmake -S csource -B "$b" -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=ON
cmake --build "$b" --target hepcat-sm-loop-inventory -j2
"$b/hepcat-sm-loop-inventory" models "$out"
ctest --test-dir "$b" -R '^sm_loop_inventory$' --output-on-failure
python3 -B tests/SM-1-loop-inventory/verify.py "$out"
```

The last command is an independent counting test using the standard
library and the [marked tree check](../checks/loop-inventory/reference.py).
It first enumerates all species assignments conserving electric charge and
the six doublet numbers separately. These are the symmetries of the
diagonal mixing model. It checks tree support, color exclusions, crossings
and spin labels. For each family it opens the loop at a marked pair of ends
and counts every way of joining them. After accounting for rotations and
reversals, the counts must agree with C++ for each loop length, as must the
numbers of closed fermion loops and products with weight 1/2.

## Coverage

The C++ program reads elementary [model 1](../../models/prtcls1.mdl),
including all charged fermion masses. There are 30 interacting fields
counting each antiparticle separately when distinct. The two helicities
of the photon belong to one field, as do the two gluon helicities. The
graviton has no interaction in the model. We scan every multiset of these
fields, with repeated fields allowed. For a given multiset we retain each
momentum label separately during sewing.

| Legs | Multisets scanned | Single adjoint excluded | Candidates | With tree support | Without tree support | Amputated products | External spin assignments |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | 465 | 3 | 20 | n/a | n/a | 142 | n/a |
| 3 | 4,960 | 13 | 71 | 54 | 17 | 682 | 566 |
| 4 | 40,920 | 37 | 297 | 257 | 40 | 37,806 | 4,467 |

The three tables retain the 53 excluded families as controls. A single
external gluon with no other colored leg cannot form a color singlet.
The independent check counts 39,932 products including 1,302 in these
controls. Other possible zeros remain in the inventory. Tree support
means an allowed interaction or joining of two cubic products. It does
not imply a nonvanishing Born amplitude for each helicity or color.
For instance, a comparison of the interference with the Born amplitude
cannot test the equal-helicity four-gluon loop.

* **Two points.** The 20 candidates are the 12 fermion pairs, `A A`,
  `A Z`, `Z Z`, `W+ W-`, `h h`, `G G`, `A h` and `Z h`. They are
  functions of the momentum squared, including mixing. Scalar-vector
  terms require an explicit contraction or cancellation test. The controls
  `A G`, `G Z` and `G h` each have six products before the color trace.
* **Three points.** Each candidate has a proper loop product. Of the 71
  families, 39 allow a decay above threshold at the model masses.
  Kinematic availability alone cannot decide whether the amplitude vanishes.
* **Four points.** There are 1,553 distinct two-to-two crossings and
  119 open decay assignments before spin selection. A proper-vertex scan
  alone misses six families. The two gluons with a charged lepton pair
  or a neutrino pair of any one generation require a composite branch.
  All six remain candidates.

## Read the generated tables

Join the files on the space-separated `family` in all-incoming order.
Do not count a crossed process as a second independent analytic amplitude.

* `families.tsv` gives the family, tree support and possible external and
  internal photon-Z substitutions on trees. These last two flags mark
  where to check [field and parameter counterterms](../../Documentation/Source/SM-counterterms.md).
  They give no numerical coefficient. Include the appropriate diagonal
  shifts as well. A tree-free process such as `A Z h` can still receive a
  mixing term from `Z Z h`.
  `links1` through `links4` sum to `amputated`. A contact with its two
  open ends joined can contribute to `links1`. `proper` counts the subset
  with no composite branch. `external_leg` and `one_point` are separate
  counts excluded from `amputated`. Count a one-point insertion first to
  avoid double counting. Handle external field factors and the chosen
  one-point subtraction in renormalization.
* `spins.tsv` lists each incoming spin assignment for three and four
  legs. The photon and gluon signs appear in the process names.
  `twice_helicities` also labels the two massive fermion spins, three
  massive vector spins and the allowed neutrino or antineutrino helicity.
  The two-point functions have no external helicity grid.
* `crossings.tsv` gives every distinct initial multiset, including inverse
  reactions. `incoming_indices` lists one-based positions in `family`,
  so `13` selects the first and third legs. The other particles are
  conjugated on crossing. Use the HEPCAT spinor crossing convention before
  computing physical helicities. Two-to-two scattering is possible at high
  enough energy. For a decay or fusion the single mass must exceed the sum
  on the other side. Threshold and closed channels remain analytic targets.

## Audit individual families

[two-point.tsv](two-point.tsv) records 20 candidate two-point functions
and three single-adjoint checks. Use the [two-point project](../../Documentation/Source/SM-two-point.md)
to regenerate the symbolic expressions and compile the SPINAS checks.
For the exact model inputs, the [independent signed table](../checks/model-two-reference/)
covers 1,053 matter coefficients and 228 electroweak bosonic coefficients
at spacelike, timelike and pole transfers. The generated two-point project
replays 326 of them. Two-point insertions have no standalone scattering rate.

~~~sh
python3 -B tests/SM-1-loop-inventory/audit-two.py tests/results/sm-loop-inventory
cmake --build "$b" --target test_sm_model_two hepcat-sm-loop -j2
ctest --test-dir "$b" -R '^sm_(model_two|two_point_spinas)$' --output-on-failure
~~~

[three-point.tsv](three-point.tsv) includes 71 candidates and 13 color
controls. Of the candidates, 39 have open decay kinematics, 24 are at
threshold and eight are kinematically closed. The audit checks the
inventory counts and source paths. Supplying a driver also exercises
the indicated symbolic selectors.

~~~sh
python3 -B tests/SM-1-loop-inventory/audit-three.py tests/results/sm-loop-inventory
~~~

## Recheck the complete inventory

With the native tests enabled and Python 3 available, set `b` to the
build directory. Recreate the list from the elementary model and
check the evidence for all 388 families and 53 color controls.

~~~sh
cmake --build "$b" --target hepcat-sm-loop-inventory
ctest --test-dir "$b" -R '^sm_loop_(inventory|evidence)$' --output-on-failure
~~~

The [catalog](../../Documentation/Source/SM-one-loop-catalog.md) links
each calculation to its own numerical tests.

## Check the particle-list constructor

Follow the [model-1 build](../../Documentation/Source/SM-one-loop-catalog.md).
The `sm_loop_list` test compares incoming labels, product counts, default
projections, and four-point spin bases against all three inventories.
The inventory files are only test inputs. HEPCAT never reads them when
constructing a result. Run the larger checks with a fresh scratch path.

~~~sh
"$b/test_loop_list" models tests/SM-1-loop-inventory --all-projects "$b/export-check" > "$b/projects.log"
python3 tests/SM-1-loop-inventory/check-particle-clients.py --build "$b" \
  --models models --spinas ../spinas --scratch "$b/client-checks"
python3 tests/SM-1-loop-inventory/check-host-clients.py --build "$b" \
  --inventory "$b/projects.log" --spinas ../spinas --scratch "$b/host-checks"
~~~

The first check writes the SPINAS projects, verifies each manifest and
removes successful exports. The second builds and runs representative
clients. The third builds the event weights for all 325 available host
exports, checks fixed signs where applicable and exercises the angular cut. It deletes
successful builds after each case. For the 49 scattering processes whose
observable is a two-body loop square or a finite Born interference it checks
one matched angle against the saved MadLoop data. It also tests three
neutrino widths and [three native Higgs widths](../checks/sm-loop-native-widths.csv).
The latter use MG5_aMC 3.8.1 and the model-1 benchmark parameters with
zero widths. Use the native decay driver with 10 requested starting points,
3 iterations and the seed in each row to repeat the survey. The other
inclusive callbacks have separate radiation checks. This check samples the callback directly
and requires neither integration package. For independent integrated
comparisons use the [host instructions](../../Documentation/Source/SM-loop-hosts.md).
These tests check reproducibility and execution. Signed amplitude
comparisons have their own tests. The optional `--formulas` mode of
`test_loop_list` writes the original 487 sample coefficients in Mathematica
format for comparison. It takes several hundred MB.

## Export an example for any family

Choose a row in any of the three tables and copy one key from
`sample_selector`. When there is more than one, spaces separate
different coefficients. For example, for `G G Z h` run

~~~sh
"$b/hepcat-loop-formulas" models sm gluonfusion.Zh.yxLh.loop mathematica
"$b/hepcat-loop-formulas" models sm gluonfusion.Zh.yxLh.loop latex
~~~

Here the two incident gluon polarizations are perpendicular. The Z is
longitudinal. Choosing all three polarizations in the scattering plane
would give zero for this product. The example keys pick individual
coefficients or spin states, including genuine cancellations. See the
SPINAS source column and catalog for the other spins and color terms.

From the root with Python 3.9 or later, this separate test regenerates the
Wolfram expressions and checks their external mass labels against model 1.

~~~sh
cmake --build "$b" --target hepcat-loop hepcat-loop-formulas
python3 -B tests/SM-1-loop-inventory/audit-exports.py "$b/hepcat-loop-formulas"
~~~

Use `--legs 4` for all four-point examples or `--sector two-pairs` to
check just the four-fermion amplitudes. The other four-point sectors are
`bosons` and `one-pair`. Add
`--wolfram-kernel /path/to/WolframKernel --pdflatex /path/to/pdflatex`
for full syntax checks. The kernel loads HEPCAT and reads the expressions
under `HoldComplete`. The TeX engine typesets each formula row in a box.
The test retains at most twelve selectors on disk at once. The labels
must be consecutively numbered and the mass parameters must match up to
crossing. This check cannot distinguish two particles with equal masses.
The numerical comparisons test the actual spin assignments and signs.

## What has been tested elsewhere

The following references identify existing separate checks and what they
cover. No row of the inventory inherits a numerical pass from them.

| Sector | Existing scope and boundaries |
|---|---|
| Two points | [Fermions](../../Documentation/Source/SM-fermion-loops.md) and [electroweak bosons](../../Documentation/Source/SM-ew.md) supply self-energies and subtractions. The [MadLoop input check](../checks/ew-madloop/README.md) probes counterterms. See the signed table above, the two mixed zero tests and the separate gluon transfer checks. |
| Three points | [Higgs decays into two neutral vectors](../checks/sm-loop-madloop/README.md) and [massive currents](../checks/massive-ew-madloop/README.md) have dedicated benchmarks. Check the actual masses in each reference. Include closed channels through analytic or crossed tests when a decay cannot be generated. |
| Four points | [Higgs scattering](../checks/fermion-madloop/README.md) has a signed virtual check. [Distinct charged pairs](../../Documentation/Source/SM-pair-nlo.md) cover electroweak corrections with massive lepton beams. [W production](../../Documentation/Source/SM-ww-virtual.md) now has a signed virtual check and an independent [MadLoop comparison with massive on-shell shifts](../checks/ew-ww-full-madloop/README.md) for a lepton beam. The [four-gluon comparison](../../Documentation/Source/SM-four-gluon.md) includes all six quark masses. It also tests the leading loop squares in all ten spin configurations for which the tree vanishes. |

For a finished family, retain the symbolic coefficients, subtraction
convention and generated SPINAS evaluation. Check the independent
reference at matching masses, couplings, widths, helicities, color and
kinematics. Keep the pole coefficients distinct from the finite part.
Where the tree vanishes, compare a signed amplitude or the leading
loop square and label which was tested. A loop square cannot fix the
phase. Phase-space integration with real radiation and infrared
subtraction is an additional test of an observable.

## Four-point coverage

[Four-point evidence](four-point.tsv) lists 297 candidates, including
40 families without a tree amplitude, and 37 separate color controls.
The columns distinguish a structural enumeration, a partial contribution,
a renormalized virtual calculation and the scope of each independent
comparison. See [the audit](audit-four.py) for the status definitions.
The `gap` column describes the scope of those virtual comparisons.
The [separate integral and radiation checks](radiation-rates.tsv)
use `incoming_family` to identify the same rows and `process` for
the crossing integrated.

~~~sh
python3 -B tests/SM-1-loop-inventory/audit-four.py tests/results/sm-loop-inventory
~~~

This verifies the inventory, linked files and selected reference grids.
A recorded reference may be restricted to a crossing, a mass limit or one
coupling order. The audit does not run the amplitude tests.

## Review denominators in the symbolic examples

~~~sh
python3 -B tests/SM-1-loop-inventory/audit-denominators.py "$b/hepcat-loop-formulas" > "$b/denominators.tsv"
python3 -B tests/SM-1-loop-inventory/check-angular-poles.py "$b/denominators.tsv"
~~~

The first command uses the same selectors as the export test and supports its single
multiplicity or sector filters. Build both executables together. The
columns give the family, selector, exponent, unabridged base and, at four
points, the all-incoming order returned by `hepcat-loop --list`. Regenerate
old reports before running the angular check. A blank exponent and base record a selector
with no negative powers. Use a TSV reader that handles quoted fields.
These are occurrences in the symbolic expression graph. A kinematic
factor in a helicity normalization, a physical exchange denominator and
a parameter inside an integral have different meanings. The listing
alone cannot certify regularity. The current, mixed-box, exchange and
four-Higgs regressions test the reductions at exceptional momenta.

The second command needs the full table. For every inverse factor
containing `LoopCosTheta`, it finds its zero before choosing a scattering
angle. It looks for the same exchange shell in three independent sets
of test masses in the exported crossing. The angle is measured between
beam 1 and daughter 3. Exchange with daughter 4 reverses the sign of
the cosine. A coupling at one end may be induced by the loop. At least
one end must have an elementary coupling in model 1. Previously the
test accepted a match in any crossing. Those results cannot certify
the exported leg order. Nonlinear angular dependence, an unrecognized zero
or a missing example fails the check. This tests the location of the
pole. The signed comparisons still have to check the residue and the
external spin and color conventions. Factors independent of the angle
remain in the table for separate inspection. The four-point export test
also checks the mass of each leg in this order. Exercise the crossing
and label controls independently with
`python3 -B tests/checks/test_sm_angular_audit.py`.


### Check the radiation integrations

Use `python3 tests/SM-1-loop-inventory/radiation-survey.py --list` to enumerate
the 197 radiative four-point families. Run one with `--index 5 --build "$b"
--output tests/results/aa-muons --calchep "$CH" --madgraph "$MG" --spinas "$SP"`.
Each index maps the inventory labels to a new construction and runs both hosts.
The additional probes test the poles and approach to the soft limit in
`integration/points.tsv`. Four gluons have a separate jet integral. An
independent reference run is needed to check the matrix elements themselves.

Add `--native-ufo "$UFO" --reference-points 16 --reference-samples 1024`
to request fresh MadLoop and MadGraph calculations. See the
[host instructions](../../Documentation/Source/SM-loop-hosts.md#compare-radiation-at-individual-points-and-after-integration)
and the [four-fermion example](../checks/sm-four-fermion-host.md).
Add `--records tests/results/radiation --run-id 1` to preserve compact
reports after a complete run of both hosts and the independent check.
Use a separate `--output` directory per index. Repeat with a larger run
number and new output directory to check a suspect result. The
`--records` directory can then be audited directly. For a distributed
run using separate host and reference jobs, save the list as `families.tsv` and keep the compact
host and independent records under `reports/JOB/INDEX/` and `references/JOB/INDEX/`
in a scratch directory. The job numbers are integers. Run
`python3 tests/SM-1-loop-inventory/radiation-report.py DIRECTORY --require-complete`
to audit inputs, pole cancellation, real-emission probes and integrated
differences. A newer incomplete job supersedes any earlier result for
that family, so a stale report cannot turn a failed run into a pass.

### Reproduce the 197-family survey

Follow the [binary128 build instructions](../../Documentation/Source/SM-one-loop-catalog.md#build-and-inspect)
and the [host instructions](../../Documentation/Source/SM-loop-hosts.md).
Use the [external model download](../checks/sm-loop-madloop/README.md#running-the-test)
and set `UFO` to the extracted `loop_qcd_qed_sm` directory.
Run from the checkout root.
Index 5 is photon fusion to a muon pair. Use the same command with each
index from 0 through 196, with distinct output directories and the same
records directory. The integrations run for the physical crossing printed
in each export. For an array job, set `i` to the array task index.

~~~sh
i=5
dir=tests/results/radiation-study
python3 tests/SM-1-loop-inventory/radiation-survey.py \
  --index "$i" --benchmark --build "$b" --spinas "$SP" \
  --calchep "$CH" --madgraph "$MG" --native-ufo "$UFO" \
  --output "$dir/process-$i" --records "$dir"
python3 tests/SM-1-loop-inventory/radiation-report.py "$dir"
~~~

Append `--require-complete` to the report command when all jobs are
finished. When repeating a job, use a new output directory and increase
`--run-id` for that index. Even a failed export reserves the new number
and supersedes earlier results. Each row requires the two host integrals,
the MadGraph and MadLoop integral and matched event records. The audit recalculates
the signed sums and errors from the host contributions, the stratified
reference integral and its error, and the differences in the Born term,
finite virtual interference, pole, soft and integrated pole terms at
every sampled reference angle. It also checks real emission at fixed
energies and the approach to the soft limit. For four gluons, the
[jet check](../checks/gluon-elastic-madloop/README.md) uses its own
angular and resolved phase space. `REVIEW` flags a difference above four
combined sampling errors. This threshold is a diagnostic, not a
precision guarantee.

New runs sample directly over the accepted angular interval. Use
`--no-map-cut` to sample all angles and reject those outside the cut.
Both choices measure the same total rate. Mapping avoids a jump in
the integrand within a boundary cell of the sampling grid.

`--benchmark` reproduces the archived settings, including the original
choice of angular sampling. No stored amplitudes, rates or event records
are read. It uses the larger surveys
where we repeated a sector or reference grid. For the 27 leptonic, semileptonic and
same-generation exchange channels, three elastic charged-lepton families
and the six WZ channels producing leptons, we integrate directly over
the accepted angular interval with `--map-cut`. The host and reference
share the measurement. They use different amplitude calculations and
draws. For more precise calculations omit `--benchmark` and increase
`--points`, `--iterations`, `--radiation-samples`, `--reference-points`
and `--reference-samples`. For four gluons change `--jet-draws` in
place of the radiation sample counts. Keep the slicing study separate
from the statistical check. Use different seeds when assessing
convergence and retain negative fixed-order coefficients.

To reproduce the compact benchmark table after all runs finish, use

~~~sh
python3 tests/SM-1-loop-inventory/radiation-report.py "$dir" \
  --require-complete --benchmark-table "$dir/radiation-rates.tsv"
~~~

This checks the family list against `four-point.tsv`, verifies all
model masses, couplings, cuts and settings used to select the samples,
and reconstructs the angular grid from the seed. The benchmark option
accepts installation paths for SPINAS, CalcHEP, MadGraph and the UFO.
Omit it to customize the survey. The table requires a maximum pull
of at most four and a real-emission tolerance of at most `1e-7`. The table is written only if all 197 cases pass.
The individual comparisons in `validation.tsv` remain available
when the audit flags a problem. Use the ordinary report without
`--benchmark-table` when changing the sample sizes or cuts.
The four-gluon reference draws the resolved phase space separately.
Its `reference_real_seed` is derived from `reference_seed`.
For the other rows `reference_samples` counts real samples per
radiation channel per reference angle. For a gluon beam the angular
strata and the azimuthal averages take multiple evaluations per draw.

### Results of the radiation survey

The [197 signed rates](radiation-rates.tsv) use model 1 at 500 GeV,
zero widths and no parton distributions. For the veto the projected
two-body cosine satisfies `|z| < 0.8`. The maximum energy of a radiated
photon or gluon is 10 GeV. The four-gluon row uses at least two anti-kt
jets of radius 0.4 with transverse momentum above 150 GeV. Its two host
rates share a resolved contribution and its uncertainty. No other
crossing is inferred from a successful row.

| Integration | Median error divided by absolute integral | Within two combined errors | Largest absolute pull |
|---|---:|---:|---:|
| SPINAS in n_calchep | 5.4% | 194/197 | 2.68 |
| SPINAS in MadEvent | 6.9% | 184/197 | 2.40 |
| MadGraph real and MadLoop virtual | 1.9% | Reference | Reference |

Rates and sampling errors are in pb. Each pull is the host integral
minus the reference divided by the quadrature sum of their errors.
The two hosts use the same SPINAS weight. The reference uses external
matrix elements with independently matched massive counterterms.
The veto subtraction is implemented twice. The jet comparison shares
the slicing and measurement code. This is a separate Monte Carlo
integration of the same observable, without a stock MadFKS run.
In 110 cases the reference fixed-order sum is negative. These signed
integrals test the code. They are unsuitable as positive event rates.

We checked 6,176 two-body angles, 1,986 individual veto emissions and
297,094 resolved five-gluon events. The maximum difference in the Born,
virtual and subtraction coefficients normalized to the Born square
was 1.13e-12. The maximum relative difference
in real squares was 4.92e-10. For veto samples
`max_pole_over_born` records the single-pole cancellation. Both programs
also test the gluon beam double pole at runtime within 1e-7 of the Born
square. The four-gluon row records the larger residual of the two poles.

#### Sampling and follow-up

The [earlier large differences](radiation-convergence.tsv) give
18 comparisons with at least one absolute pull above three from the
preliminary and intermediate runs. They document why some sectors
required more sampling. For example, at index 107 the two points
in the last angular interval had cosines 0.606 and 0.657, missing
the rapid rise toward 0.8. The reference changed from 14.34 ± 1.11
to 19.84 ± 0.23 pb with finer strata. At index 95, after sampling
directly over the accepted interval and increasing the statistics,
the CalcHEP estimate changed from −9.052 ± 0.024 to −8.8483 ± 0.0037
pb. We retained the same cuts. These follow-ups mean the distribution
of final pulls cannot be used as an independent goodness-of-fit test.

To repeat a pilot run, omit `--benchmark` and pass the settings from
that row as options. For example, `reference_real_seed` becomes
`--reference-real-seed`. Use `--map-cut` for `True` and `--no-map-cut` for
`False`.
Use a separate records directory to keep the two studies distinct.

### Changing the jet measurement

The [native comparison](native-top/README.md) runs MadFKS with its own
subtraction, event generation and matrix elements. It compares the two
HEPCAT hosts with MadFKS for six quark masses in photon fusion at QCD
order. See [comparison.tsv](native-top/comparison.tsv) for the separate
stock and precision replay results. This test has no energy veto on the
gluon. For the [gluon dijet study](../checks/gluon-elastic-madloop/README.md)
the independent matrix elements share the slicing and measurement.

For the broader survey we add one common SPINAS real-emission integral
to each of the three original veto rates. The column `mg_plus_spinas_pb`
is therefore a hybrid. The original veto measurement and its independent
checks remain available in [radiation-rates.tsv](radiation-rates.tsv).
Each new measurement covers all 135 quark families.

| Region added above 10 GeV at R = 0.6 | Draws per family | Negative central values using the MadLoop baseline |
|---|---:|---:|
| None | 0 | 109 |
| [Gluon recombined with a tagged quark](dressed-rates.tsv) | 32,768 | 43 |
| [Two tagged jets with pT ≥ 40 GeV, third jet allowed](resolved-rates.tsv) | 65,536 | 4 |
| [Also require both tags to have abs(cos θ) < 0.8](central-rates.tsv) | 131,072 | 5 |

The photon veto and the projected angular cut in the pair rest frame
are unchanged. For gluon beams require abs(cos θ_g) < 0.95 on the added
region so the initial collinear subtraction is unchanged. Keep the pair
mass above 137.5 GeV for four quarks. To avoid zero-width exchange poles
when an incoming mass exceeds an outgoing mass, require every transfer
from a beam to a bare quark to satisfy t < −0.001 s in the new region.
The semileptonic annihilation current is exempt. Apply the transfer cut
to all four-quark families when allowing an extra jet. These are finite
tests at the model masses. They do not define massless or hadronic rates.
The error on the added piece exceeds 10% in 16 resolved cases and five
central cases. The sign count alone does not give the significance.

Reproduce the resolved table from the repository root with this loop
or distribute the indices across workers, then combine once. Choose a
fresh records directory per study.

```sh
tool=tests/SM-1-loop-inventory/dressed-survey.py
out=tests/results/resolved-study
python3 "$tool" --list | cut -f1 | while read -r i; do
  python3 "$tool" --index "$i" --build "$b" --spinas "$SP" --records "$out" \
    --resolved-jets --draws 65536 --seed 220141 || exit 1
done
python3 "$tool" --records "$out" --combine "$out/rates.tsv" \
  --resolved-jets --draws 65536 --seed 220141
```

For recombination alone omit the three options starting with
`--resolved-jets` on both commands. For central tags replace them with
`--resolved-jets --central-tags --draws 131072 --seed 315142`. The family
index is added to the base seed. The driver verifies the original table
checksum, crossing, model and cuts before combining.

For a fresh calculation at both coupling orders use

```sh
python3 tests/SM-1-loop-inventory/jet-orders.py --beam h h --quark s \
  --build "$b" --models models --spinas "$SP" --output tests/results/hhs.json
```

[jet-orders.tsv](jet-orders.tsv) records both `h h` and `A h` for six
flavours, plus denser checks. Each row specifies the options `--angles`
(`points`), `--seed`, `--angle-seed`, `--jet-seed` and `--draws`.
Two angles per stratum and 256 unresolved samples per emitter are
used in both orders. Subtract the paired results before estimating
the uncertainty in the electroweak correction. The common hard gluon
contribution cancels in this difference. All rates are signed.

For the independent light-quark repeats use the twelve runs with
jet seeds 520164 through 520175. The first eight have an up pair and
the last four a down pair from `A h`. Divide the unweighted mean total
by the mean Born rate. The error is the sample standard deviation of
the totals divided by the square root of the number of runs and by the
mean Born rate. This gives −0.076 ± 0.019 for up and +0.147 ± 0.023
for down. These errors quantify sampling only.

#### Running quark Yukawa couplings

[The 41 signed surveys](yukawa-orders.tsv) repeat the measurements
above with the Yukawa mass running at one loop. The first 33 use
three scales, 500, 250 and 1000 GeV, at the same 500 GeV collision
energy. Each group comprises three light pairs from two Higgs bosons
and eight independent up-pair runs with a photon and a Higgs boson.
The remaining eight complete both initial states for all six quarks
at the central scale. All four previously negative totals are positive
at all three scales. The photon and Higgs case still has a large QCD
correction. No sign is imposed by the estimator or its tests.

To reproduce one row from the root, set `b` to the one-loop build
and `SP` to the SPINAS directory. The indices run from 0 through 40.

```sh
d=tests/SM-1-loop-inventory
out=tests/results/running
mkdir -p "$out"
python3 -B "$d/check-yukawa.py" --run 0 -- --build "$b" --models models \
    --spinas "$SP" --output "$out/0.json"
python3 -B "$d/check-yukawa.py"
```

The last command checks the published rows without a new integration.
After generating all 41 files, `--collect "$out"` checks and writes
a replacement TSV to stdout. Each row must have an on-shell partner
in [jet-orders.tsv](jet-orders.tsv) with the same sampling. We compare
the EW corrections directly. For photon and Higgs beams at this QCD
order there is only one scalar vertex. Writing its ratio as $r$ and its
finite counterterm change as $D$, the QCD correction must become
$r^2(\Delta\sigma_{\rm QCD}+2D\sigma_{\rm Born})$.
The code checks this relation after integration and checks the hard
gluon uncertainty against the predicted $r^2$ scaling. For two incident
Higgs bosons there are both one-vertex and two-vertex terms. The full
coherent interference is needed.

The [CRunDec comparison](yukawa-inputs/README.md) tests mass evolution.
The [MadLoop comparison](yukawa-reference/README.md) checks the Born
and both counterterm choices in an independent virtual calculation.
Build `test_sm_yukawa` and run `ctest --test-dir "$b" -R sm_yukawa -V`.
The C++ test also changes top and bottom couplings separately in
$W^+h\to t\bar b$ and checks the inclusive scalar decay limit.
The [host instructions](../../Documentation/Source/SM-loop-hosts.md#run-the-quark-yukawa-couplings)
explain how to run the generated integrations. Both hosts use the same
HEPCAT amplitudes. The [matched MadFKS integrations](native-yukawa/README.md)
independently test the four originally negative rates with both on-shell
and running Yukawa couplings, including real emission and subtraction.
The earlier photon-fusion tests use different processes and the original
mass convention.

The [signed host integrals](yukawa-hosts.tsv) give both components of
each cross section. To reproduce the first pair, set the paths as in
the host instructions and run

```sh
out=tests/results/running/hu
"$b/hepcat-loop" models h h u U --spinas "$out"
python3 -B "$out/run_hosts.py" --build "$b" --models models --spinas "$SP" \
    --calchep "$CH" --madgraph "$MG" --points 64 --iterations 3 \
    --radiation-samples 128 --jet-draws 1048576 --jet-seed 571231 --seed 28433 \
    --resolved-jets --tag-pt 40 --jet-radius .6 --map-cut --yukawa-scale 500
```

For the other pairs use a fresh directory and the particle list,
seeds, jet draws and radiation samples in each row. The last four
pairs repeat the photon and Higgs calculation with independent seeds
and smaller samples. The two programs share one hard-gluon estimate
within each pair. We include its error in each total and remove it
when computing the uncertainty of their difference. The default
`check-yukawa.py` run also reports the mean difference of the four
repeats with both the propagated integration error and the standard
error from the scatter between runs. The first photon pair differed
by 2.88 sampling errors. Each additional pair differed by at most
0.52 sampling errors. The mean difference (CalcHEP minus MadEvent)
in these four runs was $(-0.025\pm0.040)\times10^{-9}$ pb using the
propagated error.

The [three extra down-quark runs](yukawa-repeats.tsv) use
`jet-orders.py --beam h h --quark d --angles 128 --draws 1048576
--seed 19147 --angle-seed 77821 --jet-seed 571232 --yukawa-scale 500`
with the build, model, SPINAS and output paths as above. Increment
all three seeds together for the next two runs. The first hard sample
is the one used by the two hosts. For the [five inclusive widths](yukawa-decays.tsv)
export the three legs in each row and use the decay instructions
with `--yukawa-scale 125`.

#### Angular convergence for photon and Higgs beams

For `A h -> t T`, index 42, retain the original survey entry and check it
with new, finer angular grids. Use the massive validation UFO and MG
installation from the 197-family run. The following commands regenerate
the independent veto columns in [jet-top-convergence.tsv](jet-top-convergence.tsv).
The final two columns add the same finite SPINAS increment as the
resolved study. Their Monte Carlo errors therefore share that increment.

The first 16-angle veto estimate of 5.665 ± 0.042 pb was low. At 128
and 256 angles the independent calculation gives 5.8627 ± 0.0055 and
5.8640 ± 0.0017 pb. Adding the resolved gluon contribution gives
6.6612 ± 0.0027 pb at 256 angles. The separate 512-angle SPINAS
calculation with its own hard sample gives 6.6635 ± 0.0013 pb,
a difference of 0.75 combined sampling errors. Keep the original
sample when quoting the initial 135-channel survey.

```sh
out=tests/results/gamma-higgs-top
mkdir -p "$out"
"$b/hepcat-loop" models A h t T --spinas "$out/project"
for n in 128 256; do
  python3 tests/checks/sm-boson-madloop-mc.py --mg "$MG" --ufo "$UFO" \
    --channel Ah --field t --points "$n" --seed "$((62137+n))" --output "$out/ref-$n"
  python3 tests/checks/sm-radiation-reference.py --mg "$MG" --ufo "$UFO" \
    --inputs "$out/project/integration.json" --virtual "$out/ref-$n/virtual.csv" \
    --samples 512 --seed "$((100637+n))" --output "$out/rate-$n"
done
python3 tests/SM-1-loop-inventory/jet-orders.py --beam A h --quark t \
  --build "$b" --models models --spinas "$SP" --angles 512 --seed 12163 \
  --angle-seed 82011 --jet-seed 540165 --draws 262144 --output "$out/orders.json"
```
