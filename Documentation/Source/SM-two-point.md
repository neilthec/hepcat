# Two-point spinor products in model 1

The elementary model supplies twelve fermions, the photon, the three weak
bosons, the Higgs and the gluon. The [audit](../../tests/SM-1-loop-inventory/two-point.tsv)
covers 20 candidate products and three additional color checks.
A two-point insertion depends on a transfer. It has no independent decay
rate or cross section. The tests compare unintegrated numerators, integrated
coefficients, pole subtractions and insertions in other amplitudes. Each
row records the available independent evidence and limitations.

## Checking the off-shell coefficients

The [signed transfer comparison](../../tests/checks/model-two-reference/)
covers all twelve fermions, photon, photon-Z mixing, Z, W and Higgs.
It retains the scalar term, both momentum coefficients, both vector
projections, the pole shifts and derivatives wherever applicable.
For an external transfer squared of zero the parallel projection
is taken by a limit. The common reduction contracts the momentum
before integration. This removes two powers of loop momentum from
the longitudinal product and keeps terms proportional to the regulator
until after multiplication by the poles.

## Build and run

From the repository root with SPINAS in a neighboring checkout, set

~~~sh
b="$PWD/tests/results/build"
t="$PWD/tests/results/two-point"
cmake -S csource -B "$b" -DCMAKE_BUILD_TYPE=Release -DSPINAS_ROOT="$PWD/../spinas"
cmake --build "$b" --target hepcat-sm-loop hepcat-loop-formulas -j2
"$b/hepcat-loop-formulas" models sm two.GG.total plain
"$b/hepcat-loop-formulas" models sm two.WW.finite latex > "$b/ww.tex"
"$b/hepcat-loop-formulas" models sm two.ne.L mathematica > "$b/ne.wl"
"$b/hepcat-sm-loop" models two --spinas "$t"
cmake -S "$t" -B "$t/build" -DHEPCAT_BUILD="$b" -DSPINAS_ROOT="$PWD/../spinas"
cmake --build "$t/build" -j2
"$t/build/two-run" models
~~~

The output includes one linked C++ project and 59 expressions in each of
Mathematica and LaTeX. The SPINAS project links the HEPCAT two-point
library. It needs the same elementary model at run time. No evaluation
of the text files is required. Both builds use the model masses and
couplings, the Z mass as the default scale and zero widths. Set up a
charged or neutral exchange using the two physical end momenta. For
example, given SPINAS particles `p` and `q` and a model `sm`,

~~~cpp
#include "two.hpp"
using namespace two_project;
const insertions loop(sm);
const transfer k(p,q,crossing::difference);
const auto self=loop.fermion("t",k);
const auto mixing=loop.boson(ew_channel::az,k);
const auto gg=loop.gluon(k);
const auto correction=loop.exchange(k,exchange_born);
~~~

Use `crossing::sum` for the sum of momenta. A transfer has two momentum
matrices and a squared invariant. It has no mass-shell spinors. To insert
the momentum and mass terms with explicit spinors, supply two bras and
two kets to `loop.contract("t",k,angle,square,ket_angle,ket_square)`.
This returns the two unlike-end sandwiches times their chiral
coefficients and the two like-end brackets times the scalar coefficient.
For the inverse coefficient use the signs in [fermion_loop](../../csource/sm_fermion_loop.hpp).
Use `exchange_born` only for the single gluon exchange between
conserved currents. See [the subtraction and projection](SM-gluon-cut.md)
before combining it with a vertex correction.

## Select an expression

`two_point_formula(sm,"AA.finite")` returns an `amp_expression`. Prefix
the selector with `two.` on the command line.

| Family | Selectors | Meaning |
| --- | --- | --- |
| A model fermion such as e, ne, b | L, R, S | The two momentum coefficients and the like-end mass coefficient, including the pole in the scalar moments |
| AA, AZ, ZZ, WW, hh | uv, finite | Amputated products of open dyads or scalar ends, with both momenta incoming |
| Ah, Zh, AG, ZG, hG | uv, finite | Exact cancellation after the mixed spinor or color trace |
| GG | gauge, quarks, total | Dimensionless inverse coefficient per color delta, including the UV pole, at nonzero transfer |

For the electroweak entries the symbolic expression retains the external
dyads. To compare with the transverse coefficient returned by the numerical
project, contract with two transverse ends whose scalar product is +1 and
reverse the sign. For the Higgs use the scalar coefficient directly.
The regularized results precede field and mass subtraction. A value at an
exact threshold can require a separate limit when the slope is singular.

## Why the mixed products vanish

Center the loop momentum between two links of equal mass. Their momenta
are k minus and plus half the external momentum. Reflection reverses and
interchanges them. At a scalar and a neutral vector end the difference
of the two chiral fermion traces vanishes. The sum is linear in the
centered momentum. For a massive vector pair the scalar end is symmetric,
and reversing the two links changes the sign at the vector end. We check
the polynomial coefficients exactly, retaining the dimension-dependent
part. The denominator and the integration measure are even, including
the longitudinal projection. With one external gluon and otherwise
colorless ends, each closed triplet contributes a single traceless
generator. The mixed function rejects unsupported fields or an
unrecognized product. The code never infers a zero from a failed lookup.

## Checks

Build the targets `test_sm_mixed_two`, `test_sm_gluon_cut` and
`test_sm_gluon_quark_vacuum` and run

~~~sh
ctest --test-dir "$b" -R '^sm_(mixed_two|gluon_cut|gluon_quark_vacuum|two_point_spinas)$' -V
~~~

The [generated-code regression](../../tests/checks/sm-two-point-spinas.cpp)
compares both signs of the momentum transfer, individual chiral spinor
products and five independent electroweak quadratures. The [gluon checks](../../tests/checks/sm-gluon-cut.cpp)
replay the exchanged amplitude with the complex MadLoop comparisons after
compiling the exported project. There are 104 single-flavor comparisons
and 16 complete current comparisons. The latter use a separate trace
term in the tagged background calculation. See the
[reference procedure](../../tests/checks/gluon-cut-madloop/README.md).
An external gluon at zero virtuality requires its own UV and IR separation.
