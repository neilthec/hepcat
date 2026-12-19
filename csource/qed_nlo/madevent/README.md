# HEPCAT fixed-order integration with MadEvent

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
At higher multiplicity it is usually much cheaper to choose separate
sample sizes for the finite virtual contribution and the other terms.

## Reactions and weights

The two initial particles come first. The labels `e`, `E` and `a` mean
electron, positron and photon. The channel list and default parameters
are shared with `n_calchep` in [channels.py](../channels.py).

| Born legs | Charged reactions | Pure photons |
| --- | --- | --- |
| 4 | `aaeE eEaa eaea eeee eEeE` | `aaaa` |
| 5 | `eEaaa eaeaa aaeEa eeeea eEeEa eaeeE` | zero by charge conjugation |
| 6 | `eEaaaa eaeaaa aaeEaa eeeeaa eEeEaa eaeeEa aaeeEE eEeeEE eeeeeE` | `aaaaaa` |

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
137.035999084. In units of the mass, the center-of-mass energy is 2.5,
3.5 or 4.5 for up to two, three or four final charges, respectively,
and 1 for pure photons. Reactions with two or more charged pairs require
each outgoing charge to satisfy `|cos(theta)| < 0.8`. At five and six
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
photon. Build the five-, six- and seven-leg workers once and reuse them
in independent directories, including concurrent jobs on the same cluster.

```sh
runner=csource/qed_nlo/madevent/run.py
cache=tests/results/mad-event-workers
python3 "$runner" --madgraph "$MADGRAPH" --library "$LIB" \
  --process eEaaa eEaaaa --terms 4 2 --build-only --output "$cache"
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
512 initial proposals disables adaptation. Term 5 defaults to 32 points
and three iterations, a 224-point pilot only. For other terms `--quick`
starts with 1000 points instead of 10000. Check convergence with higher
statistics and independent seeds before quoting a result.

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

## Check the phase-space normalization

The optional test provider checks masses and momentum conservation and
returns simple angular weights with known integrals. The real weight
changes sign and the virtual integral is negative. This test covers
massless and massive final states and unequal incoming energies.

```sh
python3 csource/qed_nlo/madevent/check_hosts.py --madgraph "$MADGRAPH" \
  --calchep "$CALCHEP" --output tests/results/qed-host-checks
```
