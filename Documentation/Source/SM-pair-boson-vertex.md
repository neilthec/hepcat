# Weak vertices with two internal bosons

When a top emits a charged weak boson, the top becomes a bottom.
The bottom can absorb a second charged weak boson and become a top
again. Joining the two bosons to the photon, Z or Higgs gives the
three charged contributions on the top line. The corresponding
contributions on an electron line contain a neutrino.

On each line the neutral choices are ZZ and hh joined to a Higgs,
and both orders of Zh joined to a Z. HEPCAT reads the cycles and
the elementary coupling factors from model 1. Both external masses
and the full chiral and Yukawa couplings enter the spin sums.

## Extract a signed helicity amplitude

```cpp
#include "model.hpp"
#include "sm_pair_boson_vertex.hpp"

void example() {
    using namespace hepcat::sm_loop;
    hepcat::model sm("models",1,"SM",4);
    const std::array<int,4> h{-1,1,-1,1};
    const auto formula=sew_pair_boson_vertices(sm,"e","t",h);
    const auto tex=formula.outgoing.continued.latex();
    const auto wl=formula.loop.continued.mathematica();

    boson_vertex_pair pair(sm,"e","t",model_ew_inputs(sm));
    const auto point=pair.evaluate(500.L*500.L,.3L);
    const auto spin=point.helicity(h);
    const auto amplitude=spin.loop.continued.finite;
    const auto charged_top=spin.final.charged.continued;
    const auto interference=point.loop.continued.finite.real();
}
```

Choose a charged lepton beam and a distinct charged final species.
The four signs are twice the physical helicities in order, incident
fermion and antifermion followed by outgoing fermion and antifermion.
The scattering plane has zero azimuth. Supply the invariant $s$ in
GeV$^2$ and an interior scattering cosine above both thresholds,
away from poles. The example uses diagonal quark mixing and zero widths.

Use `incident` and `outgoing` to separate the corrections on the two
lines, or `neutral` and `charged` to separate the internal boson species.
Each grouping sums to `loop`. At fixed helicity, `born` is the signed
tree. For the full point, `born` is its spin-averaged square and each
loop result is $2\overline{B^*V}$ with final colors and spins summed.
The numerical results separate the complex `uv`, `ir` and `finite`
coefficients. These massive vertices are infrared finite.

At 500 GeV, $\cos\theta=0.3$ and $\mu=M_Z$ the real interference
for top production is

| Member | Meaning | UV coefficient | Finite part |
| --- | --- | ---: | ---: |
| `projected` | Dual products and scalars only | 0.0005534512 | 0.0011824618 |
| `total` | Full spin sums with four-dimensional contractions | 0.0314349023 | -0.0266303746 |
| `rational` | Finite contribution from the angular factors | 0 | -0.0003689674 |
| `continued` | Sum of the preceding two rows | 0.0314349023 | -0.0269993420 |

The first row allows an independent MadLoop comparison. It omits
the longitudinal products on all vector links, including the Z on the
other line. It is already included in `total`. These are bare vertex
corrections. The [other vertices](SM-pair-weak-vertex.md), weak terms
joining both lines, two-point contributions and counterterms must be
combined before a physical rate can be obtained.

## Reproduce the calculation

Build the [native library](../../csource/README.md). The formula writer
requires only the symbolic build. Numerical evaluation uses
`HEPCAT_SM_PAIR=ON` and [COLLIER](SM-pair-integrals.md). Run from the
repository root with `b` set to the build directory.

```sh
"$b/hepcat-loop-formulas" models sm bosonvertex.e.t.-+-+.continued latex > "$b/boson.tex"
"$b/hepcat-loop-formulas" models sm bosonvertex.e.t.-+-+.continued mathematica > "$b/boson.wl"
"$b/hepcat-sm-loop" models pairs --boson-vertices
"$b/hepcat-sm-loop" models pairs --spinas "$b/project"
```

The last part of the formula selector can be any member in the table,
`tree`, or one of `incident`, `outgoing`, `neutral`, `charged` for that
part of `total`. The symbols `LoopPairC`, `LoopPairB` and `LoopTadpole`
carry the integral arguments. In the [linked SPINAS project](SM-pair-spinas.md#inspect-a-vertex-with-two-internal-bosons)
use `boson_vertices()` or run `pair-run --boson-vertices models 500 0.3`.

## Why rank two is enough

Let the internal fermion carry $k$ and the bosons carry $L=q-k$ and
$R=p-k$. Write $Q=q-p$ and $s=Q^2$. In two-component notation use
$(X,Y)=\mathrm{tr}(X\bar Y)/2$. If the other pair supplies the spinor
product $S$, the three-vector interaction, with its overall coupling
stripped off, is

$$
V(X,Y)=(L+R,S)(X,Y)+(L-2R,X)(Y,S)+(R-2L,Y)(X,S).
$$

With both longitudinal insertions this becomes
$V(L,R)=s(R,S)-(Q,R)(Q,S)$. Only one loop momentum remains.
With a scalar center use $2(L,R)=L^2+R^2-s$. Each squared momentum
can cancel the corresponding denominator and leave a mass squared.

At the fermion ends, moving $L$ or $R$ through the spin sum uses
$k\bar k=m^2+(k^2-m^2)$. The last term cancels the fermion denominator.
When both ends have a momentum, use the left identity first and retain
the original right momentum in its cancellation term. This assigns
each contribution once. Shift the integration origin to a surviving
link before evaluating the tensor coefficients.

The remaining products are at most quadratic in $k$. A contraction
around a momentum gives $2-D$, while an adjacent momentum and its
adjugate give $D$. The terms proportional to $\epsilon$ at
$D=4-2\epsilon$ multiply the UV pole of the triangle metric moment
to give `rational`. The external spinors always have two components.

## Independent tests

```sh
ctest --test-dir "$b" -R '^sm_(boson_vertex_formula|boson_vertex_cli|pair_boson_vertex|pair_spinas)$' --output-on-failure
```

The test checks the massive spin sums before integration, the direction
of the spectator momentum, scale variation and replay of the signed
symbolic expressions. The [independent Feynman calculation](../../tests/checks/ew-boson-vertex-reference/README.md)
retains the unreduced numerator up to rank six and uses COLLIER
with 113-bit integrals, twice with different momentum routings.
[MadLoop](../../tests/checks/ew-boson-vertex-madloop/README.md) independently
reduces the projected contribution with local rational and counterterm
vertices disabled. The tests cover model masses and an additional
diagnostic mass of 35 GeV for the electron and its Yukawa coupling.
No reference inputs enter construction.
