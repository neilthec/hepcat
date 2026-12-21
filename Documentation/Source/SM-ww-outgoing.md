# Bosonic vertices and photon emission in W pair production

Use the elementary model and either an electron, muon or tau beam.
The masses, weak angle, electric charge and Yukawa couplings belong to
the same model. Widths are zero. In the virtual term the physical
ordering is the negative lepton, positive lepton, W-, W+. The numerical
API takes energy **squared** in GeV² and the W- scattering cosine.

```cpp
#include "model.hpp"
#include "sm_ww_outgoing.hpp"
#include "sm_ww_real.hpp"

hepcat::model sm("models",1,"SM",4);
using namespace hepcat::sm_loop;
const auto in=model_ew_inputs(sm);
const ww_spins h{-1,1,0,0};
const auto f=sew_ww_outgoing(sm,"e",h);
const auto tex=f.loop.latex();
const auto wl=f.loop.mathematica();
const auto x=evaluate_ww_expression(f.loop,sm,in,250000,0.3L);
const ww_outgoing outgoing(sm,"e",in);
const auto point=outgoing.evaluate(250000,0.3L);
const auto y=point.helicity(h).loop;
const auto average=point.loop;
const auto radiation=sew_ww_real(sm,"e");
```

The two complex quantities `x` and `y` give the same Laurent coefficients
of the signed amplitude. The finite part here is
$-1.6208149503+5.9419228205i$. The average is of $2B^*V$ with the full
tree $B$, including the neutrino exchange. Its finite part is
$0.1468258860-0.5378239923i$. This is one contribution to the virtual
amplitude. The [incident end](SM-ww-neutral.md) already includes the
neutral exchange shifts and the external residues for this tree term.

## Sewing and integration

The loop planner supplies 13 bosonic triangles and 15 two-link products.
In the latter case two external particles meet at a local interaction.
Each vector spin sum either joins two spinor slots or inserts its
momentum product on both ends with the inverse mass squared. The
longitudinal option exists only for a massive vector. Contract an open
path between two end matrices $U,V$ as
$U \\cdot V=\\mathrm{tr}(U\\bar V)/2$. A closed dual trace gives
$D=4-2\\epsilon$. For example,

$$
\\int (k\\cdot U)(k\\cdot V)
= (U\\cdot V) C_{00}
 +\\sum_{i,j=1}^2 (q_i\\cdot U)(q_j\\cdot V) C_{ij}
$$

for a triangle with shifts $0,q_1,q_2$, suppressing the common measure
and three denominators. For a trace, contracting the two loop slots gives
$D C_{00}+\\sum_{i,j} (q_i\\cdot q_j) C_{ij}$. Keep the finite contribution
$-2$ times the pole of $C_{00}$. The implementation collects the
multiplicities of all pairings as integers before numerical evaluation.
In the symbolic calls `LoopPairB`, `LoopPairC` and `LoopPairD`, each
leading pair of indices `-1,-1` gives a metric and each positive index
gives a chord. The zero padding for scalar and rank-one calls is unchanged.

| Component | Contents |
| --- | --- |
| `photon` | Two internal W bosons and a photon |
| `weak` | Two internal W bosons and a Z or Higgs |
| `mixed` | One internal W and two neutral weak bosons or scalars |
| `pair` | Both observed W bosons at the same local interaction |
| `single` | One observed W and the neutral end at the same local interaction |

Each component has `.full` and `.projected` members. Sum the five
`.full` values once to get `.loop`. The projection uses only the dual
products with four-dimensional numerator algebra for the independent
MadLoop test.

## Reproduction

Build as in [the integral example](SM-pair-integrals.md), using the
quadruple precision integral library for the reference tests.
`ww --outgoing` prints a grid. The generated [SPINAS client](SM-ww-spinas.md)
accepts the same option followed by the model directory, energy and
cosine.

```sh
b=tests/results/build
cmake --build "$b" --target hepcat-sm-loop hepcat-loop-formulas test_sm_ww_outgoing hepcat-ww-real
"$b/hepcat-sm-loop" models ww --outgoing
"$b/hepcat-loop-formulas" models sm wwoutgoing.e.-+00.loop latex > "$b/outgoing.tex"
"$b/hepcat-loop-formulas" models sm wwoutgoing.e.-+00.loop mathematica > "$b/outgoing.wl"
"$b/hepcat-ww-real" models e "$b/radiation"
ctest --test-dir "$b" -R '^sm_ww_(outgoing|real_)' --output-on-failure
```

The [signed comparison](../../tests/checks/ew-ww-outgoing-reference/)
uses a separate Feynman calculation and shares COLLIER for integration.
All 648 sums agree within $8.8\\times10^{-14}$ in absolute units.
The [MadLoop check](../../tests/checks/ew-ww-outgoing-madloop/) uses
independent integral reduction. The 3,240 fixed-spin and 90 averaged
complex projections agree within $1.5\\times10^{-13}$ and
$4.4\\times10^{-14}$ in units of the averaged Born square.
The [native and generated test](../../tests/checks/sm-ww-outgoing.cpp)
also checks the analytic soft pole, scale shift and symbolic replay.

The [radiative tree](../../tests/checks/ew-ww-real/) keeps both photon
helicities. The exporter writes their TeX and Mathematica expressions and
a numerical SPINAS project. Its spin labels are all incoming, so reverse
the three final spin labels for the [physical MadGraph comparison](../../tests/checks/ew-ww-real-madgraph/).
The real amplitude requires infrared subtraction before inclusive integration.
