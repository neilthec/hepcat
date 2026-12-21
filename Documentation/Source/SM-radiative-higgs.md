# Loop-induced Higgs decays with model masses

Use the constructive model 1. The ordered daughter labels `aa`, `za`
and `gg` mean two photons, a Z followed by a photon, and two gluons.
There is no tree interference. We compare the complex one-loop
amplitude itself, as well as its absolute square.

~~~cpp
#include "sm_radiative_higgs.hpp"

hepcat::model sm("models",1,"SM",4);
const hepcat::sm_loop::radiative_higgs h(sm,"za");
const auto pp=h.amplitude(2,2);
const auto tex=pp.latex_compact();
const auto wl=pp.mathematica_compact();
const auto decay=h.evaluate();
~~~

The physical daughter helicities are doubled. The two nonzero amplitudes
are the same complex coefficient multiplying the square of an angle
bracket for outgoing ++ and a square bracket for outgoing --.
In the Z channel use the corresponding spin component of leg 2.
The photon has label 3, and the scalar has label 1. In the gluon channel
the result multiplies the color delta. The longitudinal Z and the
opposite helicities vanish by rotations. Reversing the helicities
preserves the imaginary part of the scalar loop coefficient.

## Symbolic reduction

`sew_higgs_cycles` groups conjugate orientations. It requires that
the vector cycle has its regular two-link product as well. All
nonzero masses and vertex coefficients are taken from the same model.
`coefficient()` gives the result before multiplication by the bracket.
For each circulating mass $m$ write $t=(m_h^2-M^2)/(2m^2)$ and
$r=M^2/m^2$ with $M=M_Z$ in the Z channel and zero otherwise.
`LoopSimplex[3,...]` integrates over $0<x<1$, $0<y<1-x$, with
$x$ and $y$ denoting the first two parameters. Its denominator is
$1-2txy-ry(1-y)-i0$.

* The scalar and vector fermion ends give $-4+16xy$ after folding
  $x=(1-y)u$ and adding the two orientations. The axial part cancels.
  The prefactor is the Yukawa coupling divided by $m$, times the
  massless coupling, the vector average of the other coupling and
  the color trace. The latter is $1/2$ for two gluons.
* The charged spin sum and regular term determine the two coefficients
  of $1$ and $xy$ as exact polynomials. Their check is
  $16-4r-[24-2r^2+(8-4r)t]xy$. Multiply by the three cubic couplings
  divided by $2M_W^2$.

Include $1/(16\pi^2)$ once. For Z and photon, this is the physical
transverse projection. Terms purely proportional to the inner product
of polarizations, including the mixing shifts, drop out of the crossed
projection. The external photon Ward condition fixes the remaining
term. The result does not supply an off-shell mixing amplitude.

The integrated form uses these same symbolic coefficients and two
scalar moments. `evaluate()` returns the dimensionless contributions
by species, their sum, the equal-helicity amplitude in GeV, the spin
and color sum and the partial width in GeV. The width includes the
identical-particle factor when applicable. Set the quadrature order
explicitly with `evaluate(144)`. The older `higgs_decay` can reevaluate
a spin trace with the same masses using `model_higgs_inputs(sm)`.

## Export and run

~~~sh
b="$PWD/tests/results/loop-build"
out="$PWD/tests/results/radiative-example"
cmake -S csource -B "$b" -DBUILD_TESTING=ON -DSPINAS_ROOT="$SPINAS_ROOT"
cmake --build "$b" --target hepcat-sm-loop hepcat-loop-formulas test_sm_radiative_higgs -j2
"$b/hepcat-loop-formulas" models sm radiative.za.2.2 latex
"$b/hepcat-loop-formulas" models sm radiative.aa mathematica
"$b/hepcat-sm-loop" models radiative-higgs --spinas "$out"
cmake -S "$out" -B "$out/build" -DHEPCAT_BUILD="$b" -DSPINAS_ROOT="$SPINAS_ROOT"
cmake --build "$out/build" -j2
"$out/build/radiative-run" models
ctest --test-dir "$b" -R '^sm_radiative_higgs' --output-on-failure
~~~

Set `SPINAS_ROOT` to the SPINAS root before configuring. The output
contains a linked C++ project and 17 pairs of LaTeX and Mathematica
expressions. The client integrates once per channel. It uses SPINAS for
the spinors at each direction. The phase convention in the decay plane
agrees with the signed [direct MadLoop comparison](../../tests/checks/higgs-neutral-matched).
At model 1 inputs the ++ amplitudes in GeV are

| Mode | Real part | Imaginary part | Width (GeV) |
|---|---:|---:|---:|
| aa | 0.26188467 | -0.00280488 | 1.091667e-5 |
| za | 0.21631394 | -0.00016986 | 6.949783e-6 |
| gg | -0.32715947 | -0.02749266 | 1.372414e-4 |

Both the library and the compiled SPINAS project are compared with
29 signed Feynman coefficients and 56 MadLoop spin choices. A separate
check varies the integration order and rotates the decay plane.
