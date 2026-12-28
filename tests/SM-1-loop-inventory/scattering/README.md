# Model-1 scattering crossings at one loop

A particle family contains four all-incoming species. A two-to-two
reaction also specifies which two species are the beams. For example
the family `A A E e` supplies four reactions, photon fusion, annihilation
to photons, and scattering of a photon on an electron or a positron.
Each has its own phase space and initial-state average. Changing a beam
can also change the radiation and initial-state subtraction required.

From the checkout root, use the [one-loop build](../../../Documentation/Source/SM-one-loop-catalog.md#build-and-inspect)
and run

~~~sh
b=tests/results/sm-ir
d=tests/SM-1-loop-inventory/scattering
cmake --build "$b" --target hepcat-loop hepcat-sm-loop-inventory
python3 -B "$d/test_inventory.py"
python3 -B "$d/inventory.py" --build "$b" --check-guard > tests/results/scattering.tsv
python3 -B "$d/host_routes.py" tests/results/scattering.tsv --build "$b" > tests/results/host-routes.tsv
~~~

The [audit](inventory.py) asks the C++ inventory for the physical
crossings and checks the count, outgoing conjugations and inverse
processes. It regenerates a separate `hepcat-loop --spinas` project
for each requested ordering and reads `process.tsv` and
`integration.json`. Temporary exports are deleted after inspection.
For a numerical comparison, match the exact crossing first and then
use the momentum order in the export for both programs.

| Model-1 support | Reactions | Matching integration export | Different crossing | No integration |
|---|---:|---:|---:|---:|
| With a tree | 1,407 | 257 | 1,150 | 0 |
| Without a tree | 146 | 34 | 92 | 20 |
| Separate single-adjoint controls | 198 | 0 | 0 | 198 |

These counts use the unflagged export. The `--check-guard` scan also
records the `initial_pair` status after requesting `--require-crossing`.
This selects the requested beams directly for 1,262 reactions (1,228
with a tree and 34 without). For the remaining 271 nonzero reactions
[host_routes.py](host_routes.py) regenerates the project and checks
the physical ordering with the public host's reordering functions.

To run a row, give `hepcat-loop` the four `all_incoming` labels, the
`export_option` if present, and `--spinas` with a fresh output directory.
Pass the `host_option` column, if populated, to that project's
`run_hosts.py` along with the usual installation paths. For instance,
`A Ne Z ne` uses `--physical-order A Ne Z Ne` on the generated host.
The last two physical labels specify outgoing particles. In particular
the outgoing antineutrino becomes a neutrino in the all-incoming request.
Verify the reaction in the run log and `integration/inputs.json`.
The [inverse fermion checks](inverse.md) give additional examples.

The 20 unavailable reactions are the crossings of `A A A h`, `A h h h`,
`A G G h` and the three neutrino pairs with two gluons. The exporter
reports a charge-reversal zero or a vanishing massless projection. The
audit records the reason without evaluating those amplitudes.
The 198 controls are excluded by color before numerical integration.

The constructor currently sorts each family in
[sm_loop_selectors.cpp](../../../csource/sm_loop_selectors.cpp).
[sm_loop_monte_carlo.cpp](../../../csource/sm_loop_monte_carlo.cpp)
selects the physical process for the two hosts. A matching point client
can exist separately. For example the three charged-lepton annihilation
reactions producing a W pair have a supplementary `ww` project while
the common host export uses W beams.

* `process` and `inverse` identify physical reactions with no duplicate
  row for a permutation within either the incident or the final pair.
* `all_incoming` gives the actual HEPCAT request with the beams first.
  `incoming_indices` selects them by one-based positions in `family`.
  `spinas_projects` lists only clients for the requested crossing.
* `exported_process` gives the actual reaction in the integration export.
  `host_status` records whether it matches. `provider` and `weight`
  are populated only for matching exports. Read the weight to distinguish
  squared loop amplitudes, finite interference and radiation calculations.
* `--require-complete` returns nonzero after writing the table if any
  candidate lacks a matching host, including the reported zeros.
  When `--check-guard` is present, it uses the `initial_pair` status.

No row certifies a numerical comparison with MadLoop or a native MadFKS
integration. In particular, never assign the integral for one reaction
to all crossings of its family.

## Numerical coverage by family and by reaction

Use [coverage_report.py](coverage_report.py) after running the sector
audits. It writes every reaction even if no results are available yet.
It never assigns the result for one choice of beams to another. A point
comparison and an integrated comparison have separate columns.

~~~sh
d=tests/SM-1-loop-inventory/scattering
python3 -B "$d/coverage_report.py" tests/results/scattering.tsv \
  --radiation "$reports/validation.tsv" \
  --inclusive-points "$ew" "$nu" "$strong" "$nu_strong" \
  --finite "$finite/integrals.tsv" \
  --extra "$orders/inverse.tsv" --extra "$orders/crossed.tsv" \
  --extra "$finite/inverse-zero.tsv" \
  --annihilation-points "$annihilation/points.tsv" --madfks "$annihilation/comparison.tsv" \
  --inverse-points "$inverse/points.tsv" \
  --madfks "$neutral/comparison.tsv" --madfks "$massive/comparison.tsv" \
  --madfks "$quarks/comparison.tsv" --madfks "$gluons/comparison.tsv" \
  --madfks "$current/comparison.tsv" --madfks "$elastic/comparison.tsv" \
  --madfks "$inverse/comparison.tsv" --output tests/results/coverage.tsv
~~~

For [annihilation to bosons](annihilation.md) supply the reverse MadLoop
grid transformed by CPT and the real radiation tests with the requested
beams in `--annihilation-points`. Also pass `--annihilation-direct` once
per reaction with its direct MadLoop grid. The point comparison stays
pending until both checks are available. The integrated comparison
requires a separate native MadFKS calculation with the requested beams.

Add `--families-output tests/results/sm-loop-families.tsv` for a
297-row summary. `primary_complete` applies to the single reaction
chosen for each family. `all_complete` requires every distinct choice of
incident particles. The last two columns list the reactions still
needing point or rate checks. A verified zero requires a MadLoop point
check. The 37 color controls stay in the detailed reaction report.

Supply only the inputs you have. Use the [inclusive](inclusive.md),
[inverse](inverse.md), [current](current.md), [radiation](../README.md),
[finite](../finite-scattering/README.md), [other beam orders](../finite-crossed/README.md)
and [MadFKS](../native-neutral/README.md) instructions to produce them.
The radiation survey contributes point checks only. Its comparison using
the same subtraction and phase space does not count as independent
MadFKS integration. A radiative rate needs the independently audited
native estimate and both unmodified host runs, all at the same settings.
For a loop-induced reaction the reference includes a native MadEvent
survey. For finite interference it is the MadLoop angular integral.
For loop-induced rates, a native statistical error as large as the
16-angle cross section leaves the comparison open even if the pull is
small. For a missing or flagged native survey, pass the audited retry from
[the finite survey procedure](../finite-scattering/README.md) as
`--finite-supplement combined.tsv`. This records the original status,
the original native estimate if present, the method, pole warnings and the new result
separately. The beam order, both public host rates, MadLoop stability,
angular convergence, independent seed and statistical pulls must pass
the checks before the comparison counts.

For a primary loop-induced reaction, the coverage table keeps the original
`madevent_job`, rate and call count alongside the optional `confirm_job`,
`confirm_pb`, `confirm_error_pb` and `confirm_calls`. The columns
`ch_vs_confirm`, `me_vs_confirm` and `confirm_vs_ml` give the signed pulls
from the finite survey report. A requested confirmation marked
`CONFIRM_MISSING` stays open even when the original survey has finished.

If the direct inverse grid failed, a separate beam or precision replay
can resolve that flag only when the supplemental audit uses the exact
replay grid, reproduces the point and pole residuals and retains all
three original Monte Carlo measurements. The report preserves the first
point discrepancy and angular integral. A replay of the points by itself
does not validate a rate.

If this comparison gives `RATE_REVIEW` alone, keep the verified point
result and leave the integral open. To test for loss of precision, rerun
the independent native survey with `--precision quadruple` in a new
directory. Keep the seed, statistics, cuts, masses, two public host runs
and verified grid fixed. Run `finite-scattering/supplemental.py` again
with the new native directory. Pass both reports to the coverage check.

```sh
--finite-supplement original/combined.tsv \
--finite-native-precision original/combined.tsv fixed/combined.tsv
```

Keep each native directory with its `inputs.json` and `rates.tsv`. The
fixed survey must retain `madloop_status.tsv` and each grid's `results.dat`
under `process/SubProcesses` or in the compact `log.tgz` archive. The
audit checks that the precision counters cover every recorded call,
including initialization, and that no rescue failed. The native and
host comparisons must pass the same angular and statistical tests as
before. The original automatic result and its pulls remain in the report.

A verified zero needs a point check only. One-adjoint color controls
remain visible and are outside the physical reaction count.

Use `--require-complete families` for the 297 primary reactions or
`--require-complete crossings` for all 1,553 physical beam choices.
Use `--precision-repeat review.tsv` for each additional
[finite interference run](../finite-scattering/README.md) made with
`host_repeat.py`. This preserves the original host results, checks
the independent seed and requires more calls for both hosts.

For a MadFKS rate outside three combined standard errors, run both
exported hosts with more calls and a fresh seed. Use the sector reporter
with the original MadFKS calculation and pass the new comparison to
`--madfks-repeat host-repeat/comparison.tsv`. If a discrepancy persists,
run every native correction order again in a separate work directory,
with independent seeds and more points. Use the same measurement,
model, spin average and cuts. Run the sector reporter again against
the **same** higher-statistics host outputs. Keep both reports, including
their `orders.tsv` files, and add
`--madfks-confirm host-repeat native-repeat` to the coverage command.
The second directory should contain only the new native calculations
for the disputed reactions.

The audit reconstructs the two signed native sums, checks that each
contains the Born contribution exactly once and requires a smaller
combined native uncertainty. The initial estimates stay in the table.
The `CH_repeat_pull` and `ME_repeat_pull` columns compare the new host
runs with the first native estimate. The `CH_confirm_pull` and
`ME_confirm_pull` columns use the independent native repeat. Either
absolute pull above three leaves the reaction under review. A rate
comparison cannot clear an unresolved point check.

If you plan both reruns together, use `--madfks-confirm` for those
reactions even when the larger host survey agrees with the first native
estimate. Leave those entries out of `--madfks-repeat`. The larger native
calculation still has to pass against the new hosts. The original host
pulls against that calculation are recorded under `CH_original_confirm_pull`
and `ME_original_confirm_pull`.

For charged boson comparisons the two fresh surveys may use different
numbers of spin workers. The projections are summed in a fixed order.
The audit records the two counts in `confirm_spin_workers` and requires
the same angular map, cuts and model parameters. A resumed survey still
requires the original spin worker count.

For a stock quadruple-precision survey without an earlier measurement,
pass `--finite-fixed-survey combined.tsv` instead of `--finite-supplement`
to `coverage_report.py`. This also checks the compiled beam settings,
individual MadLoop grid counters and the original native rate. Keep
`process/Source/run_card.inc` and the original `results.dat` files.
For an archived export, `log.tgz` in the parent of `native/` must
contain the native project and its matching `inputs.json`, `rates.tsv`
and `madloop_status.tsv`. The separate MadEvent integration of the
HEPCAT result cannot provide this evidence.

If an independent loop-induced survey fails, keep its original
`--finite-supplement` report. To check a precision replay, add
`--finite-native-precision original.tsv quadruple.tsv`. If the
quadruple-precision survey still fails and the generated beam settings
were wrong, also supply
`--finite-native-beams quadruple.tsv fixed-beams.tsv`. Retain the new
`process/Source/run_card.inc` or copy it into the new native results
directory alongside `inputs.json`. The audit checks the compiled PDF
labels, polarizations and beam types. It requires unchanged seeds,
physics, host rates and angular reference, and verifies both native
quadruple-precision runs against their individual grid counters.

For signed positive and negative surveys, add
`--madfks-hosts initial-export repeat-export` for **each** reaction in
the native confirmations. Use the two integration directories that
contain `inputs.json`, `components.tsv` and `rates.tsv`. The audit checks
the original and larger runs against the corresponding rates in the
reports. It reconstructs the difference of the two parts, the error
in quadrature and the number of calls in each host. The physics settings
must agree and neither random stream may be reused. See
`confirm_host_seeds` for the original and repeat seeds. If you omit this
option, the two-report comparison alone cannot verify the host streams.

For a persistent discrepancy in a signed two-component survey, fix the
replica count, seeds and statistics before running any further comparisons.
Keep the previous `--madfks-confirm` and add `--madfks-replicas plan.json`.
The following example specifies two independent estimates of the same
two correction orders. The option audits completed results.

```json
{
  "process": "e d -> e d",
  "hosts": ["initial", "repeat", "higher"],
  "reports": ["vs-repeat", "vs-higher"],
  "points": 524288,
  "grid": 16384,
  "replicas": [
    {"run": 10, "seeds": {"QCD": 201, "QED": 202}},
    {"run": 11, "seeds": {"QCD": 301, "QED": 302}}
  ]
}
```

Paths are relative to the plan. The three host folders contain the original
`run_hosts.py` outputs in order of increasing statistics. For each native
run, use the sector reporter twice with the same native files and the two
larger host folders. For run 10, put the resulting `orders.tsv` and
`comparison.tsv` in `vs-repeat/10/` and `vs-higher/10/`. Include only this
reaction's native orders in each run. Keep all planned runs, including
outliers. The audit checks both sets of exported rates, the original
measurements, distinct seeds and the signed orders in both reports.

Each native result enters the mean once. For *n* independent replicas,
the propagated error is the quadrature sum of their errors divided by *n*.
The observed standard error is reported separately in `ensemble_scatter_pb`.
Every pair of native estimates must agree within three combined standard
errors. Both hosts in each of the two larger surveys must also agree with
the mean within three combined standard errors. A failure keeps the
reaction under review. See `ensemble_runs` for the individual contributions
and pulls.

The replica audit always checks the three sets of host components.
Compare `ensemble_max_pair_pull` with `ensemble_QCD_max_pair_pull` and
`ensemble_QED_max_pair_pull` when both orders occur. A small shift of
the sum can hide opposite shifts of separate contributions. The latter
columns are diagnostics. Inspect large shifts in the individual orders
even when the total-rate test passes.

The `CH_error_over_reference` and `ME_error_over_reference` columns
give the reported one-standard-error uncertainty divided by the
absolute reference rate. A value of 0.2 means a 20% uncertainty on
that scale. A compatible result can still have poor precision. The
columns use a verified repeat when present and stay blank for a zero
reference. `native_error_over_reference` applies to native Monte
Carlo results. An angular quadrature has no Monte Carlo sampling error.

Either option returns an error for incomplete coverage after saving
the report. To produce an empty checklist, omit all numerical inputs.

Use `--transfer-points` once per distinct elastic grid, including
[neutrino beams](nu-transfer/) and two massive beams. Each massive
grid requires 16 spins at both energies and both scales for every
reaction. Use `--induced-probes` for the raw 24-angle inverse
loop-induced report from [the independent point runner](../finite-crossed/).
It contributes point evidence only. A discrepancy stays under review
even if the integrated rates agree. For separate tests of momentum
rounding and reduction precision, provide the original grid together
with `--induced-null-replay`, `--induced-beam-replay` or
`--induced-precision-replay`. These accept the inverse-point runner's
`inverse-null.tsv`, `inverse-beam.tsv` and `inverse-precision.tsv`
respectively. Create the precision report with `probe_inverse.py --report
"$quad" --original "$out"`, where the fixed-quadruple grids in `$quad`
and the automatic grids in `$out` were evaluated at the original angles.
The runner checks that the physical reaction, model and SPINAS values
agree. The summary keeps the original probe status and discrepancy and
records which replay, if any, resolved a point discrepancy. The integration
status is independent of this test. Supply independent rate reports
with `--madfks` in addition to the point grids.
