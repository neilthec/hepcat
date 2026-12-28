# Finite two-body scattering at one loop

This check uses the physical crossing printed by each model-1 export.
It covers the following **targets**. A row passes only after the numerical
comparisons in [the audit](audit.py) succeed.

| Observable | Number of targets | Independent comparison |
|---|---:|---|
| Loop square with no Born contribution | 34 | MadLoop at 24 angles, angular quadrature and a separate native MadEvent survey |
| Born plus finite virtual interference | 15 | MadLoop at 24 angles and angular quadrature |
| Vanishing physical projection | 6 | Generated SPINAS client and MadLoop at the same energy |

The six nulls are three charge-reversal cancellations and three gluon
pairs producing massless neutrino pairs. They have no integration survey.
The gluon to neutrino result depends on the incident invariant only.
Other crossings, real radiation, slicing and subtraction tests are separate.
These 55 targets have no unresolved radiation to integrate at the order
tested. A loop-induced square is the leading rate, and its next order
would require two-loop information. No number in this test is a native
MadFKS radiation integral.

## Measurement and comparison

Both HEPCAT integrations use the generated `run_hosts.py` without any
edits or injected event weights. The hosts are CalcHEP and MadEvent.
Both call the same SPINAS amplitude. After integration we call the compiled
weight at the Gauss-Legendre nodes to compare it before phase-space
integration, including its identical-daughter divisor. Each physical
incoming spin and color is averaged in the scattering weight.

Use model 1 with diagonal mixing, all charged masses, on-shell couplings,
zero widths, no parton densities, 500 GeV center-of-mass energy and
$|\cos\theta|<0.8$. The scale is $M_Z$. Each host requests 64 proposals
per iteration for four iterations, with seed $16801+i$ for index $i$.
MadEvent can change the actual proposal count. The separate native
MadEvent launch requests 40 proposals for three iterations per survey
channel, with seed $23711+i$. These are validation runs. Quote the
reported errors and actual call counts alongside rates.

[The MadLoop grid](reference.py) regenerates MG5_aMC 3.8.1 exports in
fresh directories, using the validation drivers under `tests/checks`.
The driver reads the model inputs independently of the weights. It uses
the same matching prescriptions as the [fixed-point checks](../four-point.tsv),
including the external shell and logarithm precision corrections and the
independent massive on-shell counterterms where required. The native
MadEvent survey calls [the standard native driver](../../../csource/sm_loop_hosts/native_mg.py)
with its automatic stability rescue. It receives the process and
parameters from the export. Neither reference calls the SPINAS library.

On a multicore allocation, \`--native-workers N\` lets MadEvent 3.8.1 run
independent groups of survey channels in parallel. The option works in
\`run_hosts.py\` with \`--native-ufo\`, the standalone \`native_mg.py\`, and
\`full_grid.py\`. Each channel retains its own iterations. The survey checks
the set of result files against the positive entries in \`symfact.dat\`.
An empty mapping still invalidates the ordinary survey. In a full-weight
check, this option parallelizes only the setup survey. The final integral
uses one unsuppressed map and never includes a partial survey sum.

For the grid, let $W$ be the spin and color average, including $1/2$
for identical daughters. At each angle it is either the loop square or
the sum of the Born square and twice the real part of the interference.
For quadrature weights $w_j$ on the accepted interval and momenta in GeV,

$$
\sigma = \frac{389379338\,\mathrm{pb}\,\mathrm{GeV}^2}{32\pi s}
    \frac{|\mathbf p_3|}{|\mathbf p_1|}\sum_j w_j W(z_j).
$$

The 8-node integral checks the 16-node result. The difference is a
convergence diagnostic without a statistical interpretation. The audit
flags differences larger than the smaller sampling error of the two
HEPCAT integrations. It checks the flux factor independently and reports
each difference from the 16-node integral in units of that survey's
sampling error. Between two independent surveys it uses their errors in
quadrature. Four sampling errors trigger review.

CalcHEP 3.9.2 uses $389379660$ pb per $\mathrm{GeV}^{-2}$ in
`c_source/num/q_kin.c`. The angular quadrature uses $389379338$.
The conversion alone shifts a rate by about $8.27\times10^{-7}$
relative. This matters when the angular distribution is constant and
the Monte Carlo error is nearly zero. `n_calchep_pb`, `ch_error_pb`
and `ch_vs_ml` retain the original report and pull. For the comparison
with quadrature, `ch_common_vs_ml` uses both the rate and its error
multiplied by $389379338/389379660$. This common-unit pull determines
whether the CalcHEP rate needs review against quadrature.
Pointwise differences
above $10^{-7}$ relative also trigger review. Only the six nulls have
an absolute check of $2\times10^{-30}$ on the averaged square.

## Reproduction

Follow the [binary128 build](../../../Documentation/Source/SM-one-loop-catalog.md#build-and-inspect)
and [host prerequisites](../../../Documentation/Source/SM-loop-hosts.md).
Set the absolute paths `BUILD`, `SP`, `CH`, `MG` and `UFO` to the build
containing `hepcat-loop`, SPINAS, compiled CalcHEP 3.9.2, MG5_aMC 3.8.1
and the extracted massive `loop_qcd_qed_sm` UFO. Export all five variables.
Use Python 3.10 with NumPy, mpmath and SymPy, GNU Fortran with real kind
16, and a C++17 compiler. From the repository root, run

```bash
d=tests/SM-1-loop-inventory/finite-scattering
out=$PWD/tests/results/finite-scattering
python3 -B "$d/sector.py"
python3 -B "$d/test_finite.py"
i=4
bash "$d/run.sh" host "$i" "$out" 1
bash "$d/run.sh" ml "$i" "$out" 1
bash "$d/run.sh" me "$i" "$out" 1
python3 -B "$d/audit.py" "$out" --out "$out/report"
```

Index 4 is photon fusion to a Higgs pair. The two host commands it
launches are equivalent to the following in a fresh export directory.

```bash
"$BUILD/hepcat-loop" models A A h h --spinas "$out/example"
python3 -B "$out/example/run_hosts.py" --build "$BUILD" --models "$PWD/models" \
    --spinas "$SP" --calchep "$CH" --madgraph "$MG" --points 64 \
    --iterations 4 --seed 16805 --cut 0.8 --roots 500
```

To distribute the full check, use these independent array ranges.

| First argument to `run.sh` | Indices |
|---|---|
| `host` | 0 to 48 |
| `ml` | 0 to 54 |
| `me` | 0 to 7, 9, 11, 13 to 33, 40 to 42 |
| `zero` | 49 to 54 |

Use a fresh integer run number for each retry of a given index and
task. The highest run number takes precedence even if unfinished.
Pass `--require-complete` to the final audit to require all 49 integrated
comparisons and all six null checks. The two output files are
`integrals.tsv` and `points.tsv`. Missing compact records leave a
missing status. A successful program exit by a single integration
or a structural test does not establish amplitude agreement.

For any larger discrepancy use a separate survey, for example
`bash "$d/run.sh" confirm 4 "$out" 1`. This requests 200 proposals
over four iterations with seed $6711+i$ using the same native driver.
The audit keeps the original estimate and any review flags in place.
It lists the new estimate and pulls in separate columns.


## Point checks during long integrations

The same host command with `--points-only` passes `--build-only` to
the generated `run_hosts.py` and evaluates the 24 angles in the exported
callback. Save `finite.tsv` and `inputs.json` under `probe-RUN/INDEX`
and mark success with `passed` only after the program exits successfully.
The audit keeps `HOST_MISSING` until the actual integrations finish.
When both runs exist the model inputs and the angular weights must agree.
This is optional. The complete host run checks those same angles.

## Separate native check for a lost phase-space channel

In the loop-induced process $Z h \to h h$, MadEvent 3.8.1 can return a
survey total even though an individual mapping has no accepted points.
More sampling on that same map need not resolve it. Keep the incomplete
survey as a diagnostic. Do not discard one grid and add the others.

For fixed beams, a two-body s-channel map covers the entire scattering
angle. [This independent repeat](full_grid.py) uses the same physical
input, seed, angular cut and generated driver. It integrates the **full
weight** on one such map. For the example here this is configuration 1.
Supply the `integration.json` from the HEPCAT export as `inputs`.

```bash
python3 -B "$d/full_grid.py" "$inputs" --output "$out/zh-full" \
    --madgraph "$MG" --ufo "$UFO" --config 1 --points 240 --iterations 4 --seed 23722
```

The preliminary survey builds MadLoop and the cards. None of its rates
enter the result. In the new `input_app.txt` the fourth and fifth lines
are zero. They request the unpartitioned weight and the full helicity
sum. MadLoop sums the contributions coherently before squaring. The
script checks that the generated matrix routine uses this MadLoop
result and only applies its channel partition when multichannel
suppression is active. It verifies the choices in the actual run log
and rechecks the stability counts before writing
`full-grid/supplemental.tsv`. Keep the generated matrix routine,
configuration list, run cards, seed record, logs and raw grids when
reviewing this separate check. No MadLoop or MadEvent physics routine
is changed to select this mode. A full-weight check does not turn the
original incomplete multichannel survey into a pass. To recheck the
retained `inputs.json` and `process/` evidence without regenerating the
process, run

```bash
python3 -B "$d/full_grid.py" --inspect "$out/zh-full" --output "$out/review"
```

The audit also verifies the active color projection. It checks every
generated amplitude index in the MadLoop projection table, the sum
within each color amplitude, its coherent square, and the physical
initial average and final symmetry divisor. Keep
`SubProcesses/MadLoop5_resources/`, `compute_color_flows.f`,
`loop_matrix.f` and `matrix1.f` with the archive. For an older archive
which omitted the projector, `--projection /path/to/SubProcesses`
accepts a separately regenerated copy only when both original matrix
routines agree byte for byte. The optional `pole-warnings.tsv` report
records the finite and pole values that MadEvent prints when a relative
pole test is ill-conditioned, including for nearly zero projections.
These printed diagnostics are capped by MadEvent. They do not replace
the separate direct pole checks.

For a neutrino beam, use the input emitted with the requested physical
order. The native beam polarization and the corresponding compiled
helicity table are checked before the physical spin sum is accepted.
For example, for $h \nu_e \to h \nu_e$ run

```bash
python3 -B "$d/full_grid.py" "$hosts/inputs.json" --output "$out/retry" \
    --madgraph "$MG" --ufo "$UFO" --config 1 --points 80 --iterations 4 \
    --seed 2307 --retry-stock
```

With `--retry-stock`, the script first requests an ordinary MG5_aMC
multichannel survey at the specified statistics. It runs a separate
full-weight check only if the native log explicitly reports a map with
no accepted points. A failed stability rescue remains a failure. In
either case `direct.tsv` records the same 24 angular probes from the
generated native matrix, including raw beam averages and physical
helicity sums. For elastic scattering a single massive transfer map is
also allowed. Since $t=-2|\mathbf p|^2(1-\cos\theta)$, this map spans
the angular range without reaching its pole. We verify the two-body
topology, equal incoming and outgoing masses in each slot, positive
mapping mass and zero width. We reject configurations with repeated
transfers.

The following makes a companion report for a successful separate
full-weight run. For a successful ordinary repeat omit `--full`. A
boson-only run that uses a separately generated angular table can pass
that table to `--grid` instead. Retain the original survey alongside
these reports.

```bash
python3 -B "$d/supplemental.py" --host "$hosts" --grid "$out/retry/direct.tsv" \
    --native "$out/retry" --full "$out/retry/full-grid" --output "$out/combined.tsv"
```

The report checks the input model, masses, cuts, seed independence,
stability counts, point residuals, angular convergence and host pulls.
It keeps the raw CalcHEP rate in its own units and uses the common
conversion for the pulls. `SUPPLEMENT_AGREES` applies only to this
repeat. For a loop-induced channel the comparison is to MadEvent
integrating a MadLoop square. There is no Born interference or MadFKS
subtraction at this order.

The native survey must resolve the scale of the independent 16-point
integral. We flag an error bar as large as that integral even when
the pulls happen to be small. For example, an estimate of 3 pb with a
2 pb error against a reference of 1 pb has a pull of only one. It
cannot establish agreement. This check also applies to repeats. Keep
the original survey and use fresh seeds and, where appropriate,
`--precision quadruple` for the next survey.

## Higher-statistics repeats of finite virtual observables

When a host has a large uncertainty, keep both original estimates and
their direct MadLoop angular table. From an empty scratch directory use
[host_repeat.py](host_repeat.py) with absolute paths. For instance, on
a finite four-neutrino crossing with the original 40 proposals per
iteration and three iterations we ran

```bash
python3 -B "$d/host_repeat.py" --initial "$old" --grid "$ml/direct.tsv" \
    --build "$build" --models "$models" --spinas "$SPINAS" \
    --madgraph "$MG" --calchep "$CH" --points 240 --iterations 4 --seed 28448
```

The script exports a fresh SPINAS project and invokes its ordinary
`run_hosts.py` with the same beams, cut and energy. It requires the
physical inputs to match, a distinct seed for each component, more calls
in each host and agreement between the original HEPCAT and MadLoop
points. For these channels there is no resolved radiation. The reference
is the integral of the independent MadLoop virtual contribution with its
Born term. Both host estimates and their pulls relative to this integral
appear in `repeat.tsv`, together with the initial values. A change between
the two quadrature orders exceeding a new sampling error is flagged.
Keep the records in a separate directory such as `host-repeat-2/4`.
Primary folders such as `host-1/4` are read independently by the audit.

After retaining `project/integration/{inputs.json,rates.tsv}` in the
repeat directory, recompute this report without sampling by running
`host_repeat.py --initial "$old" --grid "$ml/direct.tsv" --inspect "$repeat" --output "$repeat/review.tsv"`.
For canonical processes such as $h h \to h h$, use the corresponding
`reference.tsv` as the grid.

### Constant angular integrands

A finite two-body host run can return zero observed sampling error for
a nonzero rate. In this case keep the measured value, error and number
of calls. The audit checks that the spin-averaged weight is identical
at all 24 sampled angles. For a constant weight it multiplies the weight
by the width of the accepted cosine interval and the two-body flux,
including the ratio of outgoing to incoming momentum. The weights already
include any final-state symmetry factor.

The rate in common units, all independent MadLoop weights and both the
8- and 16-node angular integrals must agree with the corresponding constant
prediction to one part in a trillion. The report stores the predicted
rate, grid count and largest relative residual. A pull against the angular
integral is undefined in this case and stays blank. The native event
integration still requires a positive uncertainty, a resolved rate and
the usual independent comparisons. A finite grid alone cannot establish
that the exact amplitude is isotropic.
