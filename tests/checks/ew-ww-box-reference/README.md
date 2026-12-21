# Independent W pair box check

[box.py](box.py) evaluates the Feynman boxes and related contact terms
for $e^-e^+\to W^-W^+$. It shares the external two-component
[spinors](../ew-ww-reference/reference.py) and the
[quartic vertices](../ew-ww-outgoing-reference/outgoing.py) of the other
reference calculations. No HEPCAT amplitude is used. Both numerical
implementations use COLLIER for integral reduction.

## Contents

Read the species from the positron to the electron along the open lepton
line. Use $N,N'$ independently for a photon, Z or Higgs.

| Sector | Lepton propagators | Bosons exchanged between the two ends | Count |
| --- | --- | --- | ---: |
| `one` | $e$ | $N,W,N'$ in both W orders | 18 |
| `one` | $\nu$ | $W,N,W$ | 3 |
| `two` | $e,\nu$ or $\nu,e$ | $N,W$ or $W,N$ | 6 |
| `three` | $e,\nu,e$ or $\nu,e,\nu$ | $N$ or $W$ | 4 |
| `contact` | $e$ or $\nu$ | two neutral vectors, two Higgs particles or a W pair | 6 |

Here `contact` joins both observed W bosons to the two exchanged particles
at one quartic vertex. The other sectors have one cubic interaction at
each corner. Each [row](reference.csv) follows the
[outgoing W vertex conventions](../ew-ww-outgoing-reference/README.md),
including the full Born amplitude, the incident mass and Yukawa coupling,
and the order of spins. The `dual` columns keep the metric parts of the
vector products and four-dimensional numerators. The `full` columns
include the longitudinal parts of the massive vector products and the
finite terms from dimensional continuation. For each sector and
prescription, `uv`, `re`, `im`, `ir_re` and `ir_im` are the signed UV
coefficient, complex finite part and complex simple infrared coefficient
of the amplitude with the overall $i$ removed.

## Polynomial and tensor moments

Take the momentum $k$ on the first internal lepton segment reached
from the electron. To see the routing in `one`, let $p_1,p_2$ be the
incoming electron and positron momenta. If $p_3$ leaves at the cubic
vertex next to the positron, the four momenta are
$k,k+p_2,k+p_2-p_3,k-p_1$. Each mass or scalar insertion interchanges
the two spinor spaces. Keep the chirality at each vertex and expand
the open two-component product in powers of the four coordinates of
$k$. Treat the boson products separately. The two highest nominal
powers cancel when two adjacent longitudinal products contract with a
three-vector vertex. The code checks this cancellation before using
the [Cartesian tensor moments](moments.f90) through rank seven.

The collision plane spans time and two spatial directions. Write
$y$ for the remaining physical direction. Integrating the loop
momentum outside that plane requires a $D-3$ dimensional angular
average. At fixed transverse radius only two independent projections
are needed. The observed W states give at most two factors of the
projected momentum, with one further possible insertion along the
open lepton line. Odd transverse moments vanish. After taking the
even part the numerator average is

$$
 \frac{N_y(D)+(D-4)N_\perp(D)}{D-3}.
$$

Here $N_\perp$ uses an extra direction perpendicular to all observed
spinors and momenta. We anticommute each such insertion past an
orthogonal one in the alternating two-component products. A repeated
unit spacelike direction gives $-1$. There is at most one free
internal dimension sum. At fixed axis the result is therefore affine
in $D$. Evaluate $N_y$ with four and five directions, and $N_\perp$
with five and six. The radial moment of degree $2n$ is the Cartesian
$y^{2n}$ moment times

$$
 \prod_{j=0}^{n-1}\frac{D-3+2j}{1+2j}.
$$

With $D=4-2\epsilon$, multiply the order-$\epsilon$ terms of both
the angular average and the radial factor by the UV residue. The
external spin states remain four-dimensional. With `--check-angles`,
the calculation tests each affine dependence at one further dimension.
It also compares the mean of the two projections with the result at
an angle of 45 degrees between their axes.

## Checks

[verify.py](verify.py) checks the following quantities on all 648 spin
configurations.

* Move the integration origin to the last internal line. Compare the
  signed UV, infrared and finite coefficients separately.
* Add the [charged current](../ew-ww-current-reference/),
  [incoming neutral vertex](../ew-ww-neutral-reference/),
  [neutral shifts](../ew-ww-neutral-shifts/) and
  [outgoing vertex](../ew-ww-outgoing-reference/) contributions.
  The total UV coefficient vanishes. For the infrared coefficient we
  obtain
  $\alpha(\Phi_{12}+\Phi_{34}+2\Phi_{13}-2\Phi_{14}-2)
  \mathcal M_\mathrm{Born}/(2\pi)$.
  Here $\cosh\chi_{ij}=p_i\cdot p_j/(m_i m_j)$ with positive
  energies, and $\Phi_{ij}=\chi_{ij}\coth\chi_{ij}$ for initial-final
  pairs. For two incoming or two outgoing particles use
  $\Phi_{ij}=(\chi_{ij}-i\pi)\coth\chi_{ij}$.
* Compare each `dual` projection and its spin average with
  [MadLoop boxes](../ew-ww-box-madloop/) and
  [MadLoop outgoing vertices](../ew-ww-outgoing-madloop/). Multiply by
  twice the conjugate Born amplitude. Test both components of the
  resulting interference and the pole coefficients, normalizing the
  absolute residuals by the spin-averaged Born square at the same
  kinematics. The partial projections are not physical cross sections.

## Reproduction

Use the dependencies and `MG5` setting described in the
[outgoing vertex check](../ew-ww-outgoing-reference/README.md).
From the repository root run

```sh
r=tests/checks/ew-ww-box-reference
b="$PWD/tests/results/ew-ww-box-ref"
mkdir -p "$b"
bash csource/qed_nlo/build-collier-quad.sh "$MG5" "$b/quad"
c="$b/quad/COLLIER-1.2.9"
gfortran -O2 -fPIC -shared -I"$c/modules" "$r/moments.f90" \
  -L"$c" -lcollier -Wl,-rpath,"$c" -o "$b/moments.so"
python3 -B "$r/box.py" "$b/moments.so" "$b/reference.csv" --check-angles
python3 -B "$r/box.py" "$b/moments.so" "$b/routed.csv" --reroute
python3 -B "$r/verify.py" --box "$b/reference.csv" --routed "$b/routed.csv"
```

## Complete signed virtual amplitude

[total.py](total.py) adds the signed contributions from all six Feynman
reference tables. Start with the renormalized
[closed fermion loops](../ew-ww-reference/) and add the full charged
current, incoming neutral vertex, neutral shifts, outgoing vertex and
box terms. The closed total already contains its own on-shell shifts.
The neutral shift table gives only the photon, Z and Higgs exchanges
in its Born column. All other tables give the full tree. The script
checks those conventions and sums each Laurent coefficient separately.

In [total.csv](total.csv) the sign and helicity order match the box
table. The fields `born`, `uv`, `ir_re`, `ir_im`, `re` and `im` give the
Born amplitude, the residual UV coefficient, the complex infrared
coefficient and the complex finite part. No interference or spin
average has been taken. The script checks UV cancellation and the
soft factor above without replacing the calculated poles.

```sh
python3 -B "$r/total.py" "$b/total.csv"
cmp "$r/total.csv" "$b/total.csv"
```
