# Closed fermion loops in lepton annihilation to a W pair

Use model 1 with the measured inputs stored in the model, diagonal
quark mixing and zero widths. We treat both W bosons as stable external
particles. This calculation gives the Born amplitude and the complete
contribution from **closed fermion loops** and their on-shell
counterterms. The [open charged current](SM-ww-current.md) is available separately.
The full electroweak correction requires the remaining virtual terms
and real photon emission.

## Get the signed expressions

From the checkout root, with `hepcat-loop-formulas` built in `$b`, run

```sh
b=tests/results/build
"$b/hepcat-loop-formulas" models sm ww.e.-+00.loop latex > "$b/ww.tex"
"$b/hepcat-loop-formulas" models sm ww.e.-+00.loop mathematica > "$b/ww.wl"
```

Use `e`, `m` or `l` for the incident electron, muon or tau. The first
two signs refer to the lepton and antilepton, and the last two to the
outgoing $W^-$ and $W^+$. Zero denotes a longitudinal W. Replace `loop`
by `born`, `triangles` or `shifts` to see the tree, proper three-point
products or the two-point products and on-shell variations separately.
The latter two expressions have ultraviolet poles individually.
The loop correction is their sum. No numerical integral library is
needed to obtain any of these expressions.

```cpp
#include "model.hpp"
#include "sm_ww_closed.hpp"

using namespace hepcat::sm_loop;
hepcat::model sm("models",1,"SM",4);
const ww_spins h{-1,1,0,0};
const auto form=sew_ww_closed(sm,"e",h);
const auto latex=form.loop.latex();
const auto wl=form.loop.mathematica();
```

The C++ spin labels are **twice** the physical helicity. We take the
scattering plane at azimuth zero and suppress the common overall $i$.
The expression retains the model parameters, squared collision energy
`LoopS`, scattering cosine `LoopCosTheta`, dimension `D` and the one-loop
moments.

The vacuum insertion between two electromagnetic ends carries a
factor of $s$. For both $\gamma\gamma$ and $\gamma Z$ insertions
HEPCAT takes the remaining coefficient directly from
[the two-point moments](SM-ew.md). The first insertion leaves a single
photon pole. The second leaves only $1/(s-M_Z^2)$. This applies to the
symbolic expression and the numerical evaluation.

## How the contraction works

With $X,Y$ the two outgoing W spin products, take $X$ at the first
charged end along the fermion flow and $Y$ at the second. Let $P$ be
the total incoming momentum and $B$ the momentum of the second W.
The cycle planner determines the orientation and both fermion species
from the model. Interchanging the charged ends interchanges their
momenta as well. The three links are $k$, $k+B$ and $k+P$. The first
and last have mass $m$ and the middle link has the partner mass $n$.

With $J$ the incident neutral spin product, a left-handed coupling at
the neutral end gives

$$
 \operatorname{tr}\big[Y\overline{(k+B)}X\overline{(k+P)}J\bar k\big].
$$

The bar denotes the two-component adjugate. The right-handed term
replaces both momenta adjacent to $J$ by $m$ and uses $\bar J$.
A scalar end replaces either adjacent momentum by $m$ and sums the two
possibilities. It retains the sign from closing the fermion line.
The spin sum at the neutral Z link includes the longitudinal
projection of the incoming pair. Its divergence is small for the
electron. Dropping it changes the signed result.

We keep all members of the six doublets, their color multiplicities
and the mass dependence of every link. The [triangle integral](SM-pair-integrals.md)
uses moments through degree three. When two loop momenta are contracted
across one vector end, the factor relative to the four-dimensional
spinor contraction is $(D-2)/2$. For $D=4-2\epsilon$, the product with
a simple pole leaves an additional finite term equal to minus its
coefficient. The symbolic and numerical calculations both retain it.

The neutral two-point insertions and real mass and charge shifts use
the [electroweak two-point calculation](SM-ew.md). Both external W
spin products contribute half of the W residue shift. Hold the
momenta and external spinors fixed when varying the couplings.

## Evaluate a point and integrate

Enable `HEPCAT_SM_PAIR` and link `hepcat_sm_pair` as in the
[integral example](SM-pair-integrals.md). To reproduce the tables run
`hepcat-sm-loop models ww`. For the generated event interface see
[SPINAS output](SM-ww-spinas.md).

```cpp
const auto in=model_ew_inputs(sm);
const long double s=500.L*500.L;
const auto value=evaluate_ww_expression(form.loop,sm,in,s,0.3L);
const closed_ww pair(sm,"e",in);
const auto point=pair.evaluate(s,0.3L);
const auto spin=point.helicity(h);
const auto rate=pair.integrate(s,32);
```

Compare `value.finite` and `spin.loop.finite`. For this helicity both
give $-0.01013488496-0.00850175899i$. The Born amplitude is
$-0.13235911983$. The incident spin average `point.born` is
$0.06618308602$. The real part of `point.loop.finite` is
$2\operatorname{Re}\overline{\mathcal M_0^*\mathcal M_1}=0.00670930865$.
Each W spin is summed. Use `value.uv` and `value.ir` to check the poles.

For integration, let $a$ and $b$ be the incoming and outgoing
center-of-mass three-momentum magnitudes. Since
$-t=(a-b)^2+2ab(1-\cos\theta)$, we use
$\log[-t/(a-b)^2]$ to resolve the forward region. The same triangle
moments enter all angles and all 36 helicities. The two-body flux and
phase space are included. Multiply `rate.born` and `rate.interference`
by 389379338 to convert from GeV$^{-2}$ to pb. The default angular
order is 32. Orders 8 through 256 are supported.

| Energy (GeV) | Born (pb) | Closed fermion correction (pb) |
| ---: | ---: | ---: |
| 400 | 10.07365267 | 0.95063062 |
| 500 | 7.54971110 | 0.70777210 |
| 750 | 4.30656668 | 0.39992937 |

## Reproduce the checks

Build the examples and `test_sm_ww_closed` and `test_sm_pair_integrals`.
Configure `SPINAS_ROOT` to include the generated code tests. Then run

```sh
ctest --test-dir "$b" -R '^(sm_ww_.*|sm_pair_integrals)$' --output-on-failure
```

The [signed Feynman calculation](../../tests/checks/ew-ww-reference/README.md)
uses separate contractions, scalar subtractions and Cartesian tensor
integrals. Both it and HEPCAT use COLLIER. The [MadLoop check](../../tests/checks/ew-ww-madloop/README.md)
uses CutTools and separately computed massive on-shell subtractions.
It projects both parts of the interference. It cannot determine a
signed loop amplitude when the Born amplitude vanishes.

The [regression](../../tests/checks/sm-ww-closed.cpp) checks all
36 spin choices at each of three energies and three angles. It repeats
them with the electron mass increased to 35 GeV as a stress test,
including the corresponding Yukawa and closed-loop changes. The
largest absolute difference from the 648 complex Feynman amplitudes
was $5.27\times10^{-16}$. The largest discrepancy in the fixed-spin
MadLoop comparison, normalized by the spin-averaged Born square, was
$2.59\times10^{-14}$ or less. The independent rate integration uses
a cubic angular map and 96 nodes. Only the physical model inputs
enter the rate table.
