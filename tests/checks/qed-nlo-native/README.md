# Independent MadGraph5_aMC QED cross sections

From the HEPCAT repository root, with a clean MG5_aMC 3.8.1 installation,
its Python dependencies, GNU make and a Fortran compiler available, run

```sh
python3 -B tests/checks/qed-nlo-native/run.py /path/to/MG5_aMC
```

The default scratch directory is `tests/results/qed-nlo-native`. It must be
empty or absent. The script uses a private copy of MadGraph and builds
CutTools. Use `--channels eaea eeee` to select reactions or `--pilot-only`
to check generation and integration cheaply. Specify a different empty
directory with `--work` for a second invocation. Each generated job runs
with a single core. No HEPCAT amplitudes or interpolation data are read.

| Channel | Unpolarized reaction | Acceptance |
| --- | --- | --- |
| `aaeE` | photon pair to electron and positron | inclusive |
| `eEaa` | electron and positron to photon pair | inclusive |
| `eaea` | electron and photon to electron and photon | inclusive |
| `eeee` | electron and electron to electron and electron | both outgoing charges |
| `eEeE` | electron and positron to electron and positron | both outgoing charges |

All five calculations include real photon emission. In the last two rows
require `abs(cos(theta)) < 0.8` on **each** outgoing charge in the incoming
center-of-mass frame, also in the real and subtraction contributions. The
mass is 1 GeV, the center-of-mass energy is 2.5 GeV, the inverse on-shell
fine structure constant is 137.035999084, and the renormalization and
Ellis-Sexton scales are 1 GeV. In the Compton process the actual incoming
energies are 1.45 and 1.05 GeV. The two 1.25 entries in the MG card set
the invariant energy through `s = 4 ebeam1 ebeam2`.

## What the comparison tests

The script requests `QED^2=4 [QED]` and calls `calculate_xsect NLO`.
MadGraph supplies the Born and real-emission amplitudes. MadLoop with
CutTools supplies the virtual interference, and MadFKS does the local
and integrated subtraction and fixed-order integration. This is a
one-species test using a custom QED model and an adapted phase-space
generator. The result is independent of the HEPCAT evaluation.

* `qedmodel.py` constructs a one-lepton UFO from the installed
  `loop_sm` model. It retains the electron-photon tree interaction and
  adds the on-shell counterterms and Abelian rational vertices. The
  remaining unused particles do not interact. The active light-quark
  count is set to zero. For rational terms see Ossola, Papadopoulos
  and Pittau, [arXiv:0802.1876](https://arxiv.org/abs/0802.1876).
* `bootstrap.py` retains the empty QCD order slot required by MadFKS
  indexing and removes initial splittings that change a prescribed
  massive beam species. There are no parton distributions. `run.py`
  repairs generated counterterm identifiers, preserves double precision
  in the parameter card and uses the physical incoming masses and scale
  in the standalone pole check. Photon dressing is disabled. Two
  explicit recombination switches are also needed in the multiphoton
  final states.
* `fixed_beam.py` handles radiation from massive incoming charges.
  These sectors have a soft singularity and no collinear pole. The
  incoming invariant stays fixed. For a photon with energy fraction
  `xi = 2 E_gamma / sqrt(s)`, generate the recoiling pair at
  `q² = s (1 - xi)` with its two-body phase space, then boost it back
  to the incoming center-of-mass frame. The unresolved Born configuration
  uses the same angles at the full invariant energy. The FKS checks use
  `s = (p1 + p2)²` with the incoming masses included. The adapter is
  restricted to two-body Born states and a single emitted photon. The
  two-photon initial state needs no such adaptation.

## Reading the output

Each job requires MadFKS to report 20 passing pole checks, no failed
pole checks and a passing soft test for every FKS sector. The individual
diagnostics are copied to `*.checks`. A passing sector can have nonzero
individual soft-test residuals. `cross_sections.csv` uses the signed
total in pb from `res_1.txt`. The small pilot with seed 31029 is excluded
from the combination. Two production samples, seeds 31030 and 85117,
use three 4096-point grid iterations each and six integration iterations
requesting 262144 and 500000 points, respectively. The MadFKS logs report
the rounded numbers actually generated. MadFKS retains its adaptive
sampling of the virtual contribution. The combined result is the
inverse-variance mean of the two independent production samples with
standard error `1 / sqrt(sum(1 / error²))`. Agreement with a separate
provider is a numerical check at these parameters.
