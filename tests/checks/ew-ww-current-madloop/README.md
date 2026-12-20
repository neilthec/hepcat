# The charged current in W pair production

These MadLoop projections check the two proper vertices and the
neutrino insertion on the charged current in $e^-e^+\to W^-W^+$.
For each triangle we add the corrections on both ends of that exchange.
We use all four Born terms in the interference. HEPCAT constructs
the amplitude independently of these checks.

## Which terms are compared?

We start with a private copy of [MG5_aMC 3.8.1 and the electroweak
UFO](../sm-loop-madloop/README.md). Use the same physical inputs and
[36 spin choices](../ew-ww-madloop/README.md) as for closed fermion
loops. In the MadLoop calculation, Feynman gauge gives the vector
contraction corresponding to the HEPCAT dual spinor products.
For a triangle require a separate electron neutrino or antineutrino
attached to the three internal links. For the two-point insertion
require two attached neutrino lines. This selects the charged current
while keeping the same Born amplitude for each comparison.

| Sector | Internal species | Internal absolute PDG codes |
| --- | --- | --- |
| `fermion` | $e,\nu_e,Z$ | 11, 12, 23 |
| `charged` | $e,Z,W$ | 11, 23, 24 |
| `neutral` | $\nu_e,Z,W$ | 12, 23, 24 |
| `scalar` | $e,W,h$ | 11, 24, 25 |
| `photon` | $e,W,\gamma$ | 11, 24, 22 |
| `self` | $e,W$ and $\nu_e,Z$ | (11, 24) and (12, 23) |

The labels `charged` and `neutral` refer to the fermion inside the
$W,Z$ triangles. There is no Higgs coupling to the massless neutrino.
For each row MadLoop has two loops and no UV or local $R_2$
vertices. We omit these local terms and external-field variations in
the private model using the [weak box setup](../ew-weak-box-madloop/boxes.py).
CutTools integrates the four-dimensional numerator with continued
denominators, including $R_1$. Ghosts and Goldstones are excluded
from the selected loops. Each comparison is for a projected term before the
longitudinal completion, finite angular shifts and counterterms. These
terms on their own do not give a physical correction to a cross section.

## Conventions and numerical checks

We retain the model 1 masses, zero widths, diagonal quark mixing,
$\mu=M_Z$ and the center-of-mass scattering angle of the outgoing
$W^-$ relative to the incident electron. Beam e uses the model inputs.
Beam x sets the electron pole and Yukawa masses to 35 GeV everywhere.
Energies and masses are in GeV.

* `helicity.csv` gives twice the helicities in physical order
  $e^-,e^+,W^-,W^+$, followed by $|B|^2$, the double pole, single
  pole and finite real coefficient of $2 B^*V$ and its finite imaginary
  coefficient. $B$ is the full Born amplitude and $V$ the selected
  MadLoop term. The interference cannot distinguish two values of
  $V$ when $B=0$.
* `averaged.csv` retains the independent MadLoop initial spin average
  and final spin sum. We compare it to the 36 projections summed and
  divided by four. Neither file includes the flux or phase space.

We use the [W pair probe](../ew-ww-madloop/virtual.f), quadruple
precision CutTools integrands and a OneLOop on-shell tolerance of
$10^{-9}$ GeV$^2$. We require status 120 for every call. We compile
a second executable changing the [final projection](../ew-weak-box-madloop/imaginary.py)
to the imaginary part after reduction. This suffices here since no
local rational vertices are included. Reversing the reduction order
checks each component. Doubling $\mu$ shifts the finite real result
by $\log(4)$ times the single pole and leaves the imaginary result
unchanged. The largest error in the reversal and scale tests was
$4.54\times10^{-15}$ in units of the spin-averaged Born square.
The double poles vanish. The photon single pole includes both UV
and infrared parts.

## Protecting the small electron mass in the photon triangle

For the photon triangle, precision in $p^2=E^2-|\mathbf p|^2$ matters
when $p^2$ should equal $m_e^2$. The files `native-photon-averaged.csv`
and `native-photon-helicity.csv` preserve the original MadLoop
calculation. For the main tables, repeat the photon term as in the
[photonic check](../ew-photonic-madloop/README.md). A second executable
links a private copy of the CutTools scalar interface. For a computed
invariant within $10^{-9}$ GeV$^2$ of a known external squared mass,
pass the squared mass to the scalar integral routine. The other
nonzero invariant here is the spacelike transfer, far from either
window at every point. The zero photon mass also lies outside both
windows. Neither the amplitudes nor the integral functions change.

The native and repeated results have identical Born squares and
poles. With the physical beam mass the largest differences in the
finite real and imaginary projections are $1.31\times10^{-4}$ and
$2.52\times10^{-5}$ in units of the spin-averaged Born square.
With the 35 GeV beam they are below $5.58\times10^{-14}$ and
$7.80\times10^{-15}$. Widening the identification window to
$10^{-8}$ GeV$^2$ leaves the repeated results unchanged. Keep
the OneLOop on-shell tolerance at $10^{-9}$ GeV$^2$ throughout.

## Reproduction

Use the dependencies from the [closed fermion check](../ew-ww-madloop/README.md).
Run in a new, empty directory outside MadGraph, using absolute paths
without spaces. From the repository root run the following commands.

```sh
MG5=/path/to/MG5_aMC_v3_8_1
UFO=/path/to/loop_qcd_qed_sm
ref="$PWD/tests/checks/ew-ww-current-madloop"
mkdir -p tests/results
work=$(mktemp -d "$PWD/tests/results/ww-current.XXXXXX")
cd "$work"
python3 "$ref/current.py" "$MG5" "$UFO"
```

Use `--reuse` to run the generated projects again or `--replay` to
recheck the saved raw records without the build trees.
