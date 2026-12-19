# Fixed-order QED cross sections with CalcHEP

For a [direct three-way comparison](../../../Documentation/Source/QED-one-loop.md#seven-point-comparison-with-madloop-and-madfks),
use `tests/checks/qed-nlo-crosscheck.py`. Its two HEPCAT runs and
independent MG5_aMC run use matched beam, mass, coupling and cut defaults.
For sensitive seven-point runs, see the higher-precision build there.

Run from the HEPCAT root with a built CalcHEP 3.9.2 installation and the
HEPCAT QED NLO library. The latter requires COLLIER and its Fortran modules.
For example, on macOS, set `CALCHEP` and `COLLIER_ROOT` to the locations of
the two packages and run

```sh
cmake -S csource -B tests/results/nlo-build -DHEPCAT_QED_NLO=ON \
  -DCOLLIER_ROOT="$COLLIER_ROOT"
cmake --build tests/results/nlo-build --target hepcat_qed_nlo
python3 csource/qed_nlo/calchep/run.py --calchep "$CALCHEP" \
  --library tests/results/nlo-build/libhepcat_qed_nlo.dylib \
  --output tests/results/nlo-cross-sections --high-statistics
```

Use the shared library's actual extension on your platform. Supply a new
output directory for each run. Use `--quick` for a smoke test, or
`--prepare-only` to prepare the sessions without integrating. Each generated
`n_calchep` must run from the directory containing its own `channel.dat` and
`session.dat`. Keep the model directory, linked libraries and CalcHEP
installation available. Each session runs on one CPU.

The default run covers all six four-point channels. To select a subset, use for
example `--process eeee eEeE`. The first two characters denote the incoming
particles. The symbols `a`, `e` and `E` denote the photon, electron and positron.

| Channel | Physical process |
| --- | --- |
| `aaeE` | Pair production |
| `eEaa` | Annihilation |
| `eaea` | Compton scattering |
| `eeee` | Møller scattering |
| `eEeE` | Bhabha scattering |
| `aaaa` | Light-by-light scattering |

## Settings and interpretation

The defaults are a lepton mass of 1 GeV, inverse fine-structure constant
137.035999084 and center-of-mass energy 2.5 GeV (1 GeV for light-by-light).
The Møller and Bhabha channels require both final charged leptons to have
`|cos(theta)| < 0.8` relative to the beam axis. There are no beam functions.
To change the energy or other inputs, rerun the exporter. Its `--help`
option lists the controls. The subtraction profile defaults to half the
maximum photon energy. Vary `--profile` and `--seed` to test cancellation
between two- and three-body phase space.

HEPCAT supplies the spin average, symmetry factors and signed integrands.
CalcHEP supplies the flux, phase space, VEGAS integration and conversion
to pb. In four-point reactions the extra real-emission photon is leg five.
The two-body Møller and Bhabha runs use a uniform grid at the default cut
so its edges coincide with stratum boundaries. Other runs adapt the VEGAS
grid first. The estimates and errors use only the frozen grid.

In `results.tsv`, the charged-channel total is `two_body_pb + real_pb`.
The first term includes Born, virtual interference and integrated
subtraction. The second includes real radiation minus its local
subtraction. The separate Born entry is a diagnostic and must not be
added again. For light-by-light the total is the leading one-loop square.
Errors are statistical. The two signed contributions are for integration
of the specified inclusive observable. Additional cuts must be implemented
consistently in both the real and projected subtraction measurements.

## Five- through seven-point reactions

The [shared channel and weight guide](../madevent/README.md) lists the
reactions, fiducial cuts and separate NLO terms. For example, to prepare
all four higher-multiplicity workers and test one reaction, run

```sh
runner=csource/qed_nlo/calchep/run.py
cache=tests/results/ncalchep-workers
python3 "$runner" --calchep "$CALCHEP" --library "$LIB" \
  --process eEaaa eEaaaa eEaaaaa --terms 4 2 --build-only --output "$cache"
python3 "$runner" --calchep "$CALCHEP" --library "$LIB" \
  --host-cache "$cache" --process eEaaa --terms 4 2 --quick \
  --seed 3451 --output tests/results/ch-light
python3 "$runner" --calchep "$CALCHEP" --library "$LIB" \
  --host-cache "$cache" --process eEaaa --terms 5 --calls "1x1 64x4" \
  --seed 4917 --output tests/results/ch-virtual
```

Set `LIB` to the built shared library. Each `terms.tsv` contains the
individual estimates. Sum terms 4, 2 and 5 for this example. These are
small pilot integrations. Term 5 defaults to four frozen iterations of
64 requested points at five and six points. At seven points we use
four frozen iterations of 40 requests, or 360 if the final state
contains only photons. A virtual pilot can take many minutes. With no
`--terms` at seven points, the host splits the Born-space rate into
terms 4 and 5 with separate budgets, then combines them in the usual
output column. Use `--terms 4 5 2` to keep them separate. An explicit
`--calls` applies to all requested terms, so use separate calls to
increase just the tree statistics. Runs containing a seven-point process
default to seed 3127 with distinct streams for terms 4, 5 and 2. Supply
a new `--seed` for each independent repeat.

At seven points term 2 uses a frozen grid by default. The real photon
sector, the projected subtraction and the angular cuts can leave a
short training run with few nonzero weights. Adapting to that sample
can underestimate both the integral and its uncertainty. Check stability
with independent seeds before quoting an error.

The two groups in `--calls` are training and frozen production, with
calls per iteration followed by the number of iterations. `--flat` or a
training request below 512 points per iteration skips training. Actual
counts depend on VEGAS stratification. The evaluation count includes
training. The quoted cross section uses only the frozen iterations,
including the signed real-minus-subtraction weights. For seven-point reactions the
eight-leg worker supplies the six-body phase space for term 2. CalcHEP emits the
last photon first in the phase-space decomposition of term 2 and leaves
the Born particles in their original order.
