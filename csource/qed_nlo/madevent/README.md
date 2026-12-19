# HEPCAT fixed-order integration with MadEvent

For a [direct three-way comparison](../../../Documentation/Source/QED-one-loop.md#seven-point-comparison-with-madloop-and-madfks),
use `tests/checks/qed-nlo-crosscheck.py`. Its two HEPCAT runs and
independent MG5_aMC run use matched beam, mass, coupling and cut defaults.
For sensitive seven-point runs, see the higher-precision build there.

The two host programs use the same QED matrix-element provider and cuts.
See [the CalcHEP instructions](../calchep/README.md) to build the library.
Use the actual shared library suffix on your system. From the HEPCAT root,
set `MADGRAPH` to your MG5_aMC 3.8.1 installation and `LIB` to the compiled
`libhepcat_qed_nlo` shared library. For a short test, run

```sh
python3 csource/qed_nlo/madevent/run.py --madgraph "$MADGRAPH" \
  --library "$LIB" --output tests/results/me-smoke \
  --process eEaaa --terms 4 2 5 --points 32 --iterations 3 --seed 1234
```

Use separate, new output directories. Without explicit `--process` and
`--terms`, MadEvent runs the original four-point set and writes `rates.csv`.
For seven-point reactions, omitting `--terms` automatically computes
terms 4, 5 and 2 separately and combines 4 and 5 in the first rate
column. Use `--terms 4 5 2` to keep the estimates and errors separate.

## Reactions and weights

The two initial particles come first. The labels `e`, `E` and `a` mean
electron, positron and photon. The channel list and default parameters
are shared with `n_calchep` in [channels.py](../channels.py).

| Born legs | Charged reactions | Pure photons |
| --- | --- | --- |
| 4 | `aaeE eEaa eaea eeee eEeE` | `aaaa` |
| 5 | `eEaaa eaeaa aaeEa eeeea eEeEa eaeeE` | zero by charge conjugation |
| 6 | `eEaaaa eaeaaa aaeEaa eeeeaa eEeEaa eaeeEa aaeeEE eEeeEE eeeeeE` | `aaaaaa` |
| 7 | `eEaaaaa eaeaaaa aaeEaaa eeeeaaa eEeEaaa eaeeEaa aaeeEEa eEeeEEa eeeeeEa eaeeeEE` | zero by charge conjugation |

For charged reactions form the inclusive NLO cross section by adding
terms **1 and 2**, or **4, 5 and 2**. Use only one of these sums.

| Term | Integrand |
| --- | --- |
| 0 | Born, for comparison |
| 1 | Born, integrated subtraction and renormalized virtual interference |
| 2 | Real emission minus the local subtraction, with one extra final photon |
| 4 | Born and integrated subtraction |
| 5 | Finite virtual interference |

Run the pure-photon reactions separately. Term 1 or 5 gives their leading
one-loop square. There is no ordinary NLO correction to a nonzero tree in
these channels.

The default mass is 1 GeV and the inverse fine-structure constant is
137.035999084. For a charged reaction with `n` outgoing charges the
center-of-mass energy is `max(2.5, n+0.5)` in units of the mass.
For example, `eaeeeEE` uses 5.5. Pure photons use 1. Reactions with two
or more charged pairs require each outgoing charge to satisfy `|cos(theta)| < 0.8`. At five through seven
points require at least the Born photon count above 10% of the available
kinetic energy. The provider applies the same measurement to the resolved
and projected events. Its real-emission sector tags the last photon.

Both hosts report separate requested terms in `terms.tsv`. Each row gives
the signed cross section and statistical error in pb, CPU and wall seconds,
provider evaluation count and kinematics. Times include the integration
workers, provider setup and grid training. They exclude export and
compilation. Choose independent streams when combining separate runs
and add independent errors in quadrature. Keep the covariance if two
estimates use common points or a common integrated contribution.

## Reuse compiled workers

One worker suffices for each external leg count, including the radiated
photon. A seven-point cross section needs a seven-leg worker for terms
4 and 5 and an eight-leg worker for term 2. The following example builds
all workers needed from five through seven points. Reuse them in separate
directories for independent runs, including concurrent cluster jobs.

```sh
runner=csource/qed_nlo/madevent/run.py
cache=tests/results/mad-event-workers
python3 "$runner" --madgraph "$MADGRAPH" --library "$LIB" \
  --process eEaaa eEaaaa eEaaaaa --terms 4 2 --build-only --output "$cache"
python3 "$runner" --madgraph "$MADGRAPH" --library "$LIB" \
  --host-cache "$cache" --process eEaaa --terms 4 2 \
  --output tests/results/me-light --quick --seed 4283
python3 "$runner" --madgraph "$MADGRAPH" --library "$LIB" \
  --host-cache "$cache" --process eEaaa --terms 5 \
  --output tests/results/me-virtual --points 32 --iterations 3 --seed 7283
```

The cache requires the same executable environment, library path, MG root
and mass. Rebuild it after changing the provider or integration code.
`--points` sets the first iteration's number of proposals. Term 2 starts
with twice that many. Each iteration doubles this number. The ordinary
MadEvent survey uses the last three iterations. On a flat grid the host
pools their signed estimates by sample count. Training starts with a
uniform grid and adapts to the absolute weight. `--flat` or fewer than
512 initial proposals disables adaptation. Term 5 normally starts with
32 points for three iterations, a 224-point pilot. The seven-point
virtual budget starts with 32 to 192 points depending on photon count.
With `--massless-phase-space` it starts with 32. In this multiplicity
term 2 starts with 12200 points on a frozen grid to avoid learning a
narrow region from sparse signed samples. A seven-point worker sets its
subprocess seed offset to zero so a cached and a freshly compiled worker
sample the same momenta with a given seed. Otherwise the tree terms start with
10000 points, doubled for term 2. The `--quick` setting starts tree
terms at 1000, doubled for term 2. An explicit `--points` or
`--iterations` overrides these defaults for every requested term.
Use separate invocations to increase the tree statistics alone.
Even a virtual pilot at seven points can take many minutes. Check
convergence with independent seeds before quoting a result.

MadEvent supplies its own phase space, flux and survey integration. A
single scalar channel labels distinct slots for the external momenta.
The generated worker calls HEPCAT in place of its scalar matrix element.
HEPCAT includes the spin average and final-state symmetry factors. The
signed variance uses the mean of the signed weight and counts rejected
points as zero. No event sample from this survey should be unweighted
for physics use.

For the separate MadGraph matrix-element reference only, pass the
`libhepcat_qed_nlo_reference` library and
`--matrix-library '/path/{code}.so'`. The files use `m`, `p` and `a` for
electron, positron and photon. This test shares the subtraction and
integration software. The [independent MadFKS run](../../../tests/checks/qed-nlo-native/README.md)
uses its own subtraction and integration.

## Optional map for a final state containing only photons

Use `--massless-phase-space` on both the build and run commands for a
separate worker cache. The incoming particles may be massive. For
example, `eEaaaaa` has five photons at Born level and six for term 2.
With the default invariant-mass sampling, most proposals can fail the
resolved photon cuts at higher multiplicity. To test this alternative,
run the same terms and cuts with independent seeds.

At each split of an `n`-particle system into one photon and the remaining
system, sample the ratio `x = s_child/s_parent` using the cumulative
distribution `x^k (1+k(1-x))`, where `k=n-2`. Its derivative contains
the two-body phase space `1-x` and the daughter-system phase space
`x^(k-1)`. The inverse derivative times `s_parent` is the Jacobian for
the daughter invariant mass squared. This leaves MadEvent's two-body
decays, boosts, flux and survey intact. With `--flat`, the resulting
proposal is uniform in massless phase space before cuts. The optional
map works with adaptive grids too.

## Check the phase-space normalization

The optional test provider checks masses and momentum conservation and
returns simple angular weights with known integrals. The real weight
changes sign and the virtual integral is negative. This test covers
massless and massive final states and unequal incoming energies.
It compares phase-space volumes to the analytic massless result or a
separate quadrature over intermediate masses. Add `--seven-only` for all
ten charged seven-point reactions and their eight-point emission terms.
Use `--massless-phase-space` on the check command to test the alternative
MadEvent mapping for final states with photons alone. Add
`--photon-cuts` to test the resolved-energy threshold on the Born
phase space and the least-energetic photon selection on the emission
phase space separately. The check compares the former to analytic
inclusion-exclusion and the latter to the permutation fraction
`1/(k+1)` for `k+1` final photons.

```sh
python3 csource/qed_nlo/madevent/check_hosts.py --madgraph "$MADGRAPH" \
  --calchep "$CALCHEP" --output tests/results/qed-host-checks
```
