# MadLoop check of the incoming neutral vertex in W pair production

For $e^- e^+\to W^- W^+$, a neutral line joins the incoming lepton
vertex to the two outgoing W bosons. We select the three-link loops
at the lepton end by requiring an attached photon, $Z$ or Higgs and at
least one lepton inside the loop. Both orientations of a mixed $Z,h$
pair contribute. The four interfering Born terms include neutrino
exchange in every comparison.

| Sector | Internal species | Number of loops |
| --- | --- | ---: |
| `photon` | $ee\gamma$ | 3 |
| `fermion` | $eeZ$, $eeh$, $\nu_e\nu_e W$ | 7 |
| `boson` | $\nu_e WW$, $eZZ$, $ehh$, $eZh$, $ehZ$ | 7 |

The generator uses a private copy of the MG5_aMC electroweak model with
the [weak box restrictions](../ew-weak-box-madloop/boxes.py). It reads
no amplitudes or loop coefficients from HEPCAT. The species selection
excludes ghosts and Goldstones. MadLoop uses the metric part of each
internal vector contraction in Feynman gauge. We compare the corresponding
dual contractions in HEPCAT before the longitudinal contributions, local
angular terms and external variations. CutTools integrates a
four-dimensional numerator with continued denominators including $R_1$.
We require zero local $R_2$ and UV vertices. This test isolates a
contribution to the virtual amplitude. The full renormalized amplitude
requires additional terms.

## Tables and checks

The [W pair probe](../ew-ww-madloop/virtual.f) evaluates all 36 spin
choices for each of 18 inputs. We use $\sqrt{s}=400,500,750$ GeV,
$\cos\theta=-0.64,0.30,0.79$ measured from the electron to the $W^-$,
$\mu=M_Z$, zero widths and diagonal quark mixing. Beam `e` uses the
model 1 electron and Yukawa masses. Beam `x` sets both to 35 GeV.

* `helicity.csv` gives twice the helicities of $e^-,e^+,W^-,W^+$ in
  physical order. For Born amplitude $B$ and selected loop term $V$,
  the last six columns give $|B|^2$, the double pole, single pole and
  finite real coefficient of $2B^*V$, then its finite imaginary
  coefficient and imaginary single pole. A second executable changes
  the final CutTools projection to the imaginary part for each Laurent
  coefficient. This matters for the timelike photon term, where the
  single pole has an imaginary part. These projections lose sensitivity
  to $V$ when $B$ vanishes.
* `averaged.csv` records the independent initial spin average and final
  spin sum. We verify that it agrees with the sum over the 36 spin
  choices divided by four. Neither table includes flux or phase space.

All runs gave status 120 with quadruple precision CutTools integrands.
Both double poles vanished. Reversing the reduction order checked every
coefficient. Doubling $\mu$ shifted the finite result by $\log(4)$ times
the complex single pole. The largest discrepancy in these checks was
$9.08\times10^{-15}$ in units of the spin-averaged Born square.

## Photon shell check

For $m_e=0.0005$ GeV, roundoff in $E^2-|\mathbf p|^2$ can affect a
photon triangle near the electron mass shell. We retain unmodified
MadLoop results in `native-photon-helicity.csv` and
`native-photon-averaged.csv`. For the main tables we repeat the
[charged-current shell check](../ew-ww-current-madloop/current.py).
At the scalar integral interface alone, the replay uses the known
external squared mass when the computed invariant lies within
$10^{-9}$ GeV$^2$ of it. The other invariant $s$ and zero are both
outside these windows. The OneLOop on-shell tolerance remains
$10^{-9}$ GeV$^2$ throughout.

The largest changes to the finite real and imaginary projections in
units of the spin-averaged Born square were $4.79\times10^{-4}$ and
$1.73\times10^{-4}$ for beam `e`. For beam `x` they were below
$3.03\times10^{-13}$ and $3.06\times10^{-14}$. The Born squares and
poles were unchanged. Repeating the replay with a ten times wider
mass window left all results unchanged.

## Reproduction

Use [MG5_aMC 3.8.1 and the electroweak UFO](../sm-loop-madloop/README.md).
From the repository root, run in a new directory outside MadGraph and
use absolute paths without spaces.

```sh
MG5=/path/to/MG5_aMC_v3_8_1
UFO=/path/to/loop_qcd_qed_sm
ref="$PWD/tests/checks/ew-ww-neutral-madloop"
mkdir -p tests/results
work=$(mktemp -d "$PWD/tests/results/ww-neutral.XXXXXX")
cd "$work"
python3 "$ref/neutral.py" "$MG5" "$UFO"
```

Add `--reuse` to repeat the calculation with the generated projects,
or `--replay` to check existing raw output and recreate the tables.
