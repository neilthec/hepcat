# Massive weak vertices with two internal fermions

In a charged lepton pair annihilating to a distinct charged pair, the
photon, Z or Higgs can couple to the fermion inside a weak loop. For
example, the W changes a top to a bottom, so the neutral interaction
between the two W ends acts on a bottom. HEPCAT obtains the internal
species, their masses and the three couplings from the elementary cycles
of model 1. It performs the same construction on both fermion lines.

The result covers triangles with two internal fermions and one massive
boson, including their reduced integrals. The [triangles with two internal
bosons](SM-pair-boson-vertex.md), the other weak corrections and the counterterms must also be
included before calculating an electroweak rate. The photonic loop and
the [terms joining the two lines](SM-pair-weak-box.md) are separate.

## From a signed expression to a numerical result

```cpp
#include "model.hpp"
#include "sm_pair_weak_vertex.hpp"

void example() {
    using namespace hepcat::sm_loop;
    hepcat::model sm("models",1,"SM",4);
    const std::array<int,4> h{-1,1,-1,1};
    const auto formula=sew_pair_weak_vertices(sm,"e","t",h);
    const auto tex=formula.loop.continued.latex();
    const auto wl=formula.loop.continued.mathematica();
    const auto local=formula.outgoing.rational.plain_text();

    weak_vertex_pair pair(sm,"e","t",model_ew_inputs(sm));
    const auto point=pair.evaluate(500.L*500.L,.3L);
    const auto spin=point.helicity(h);
    const auto signed_amplitude=spin.loop.continued.finite;
    const auto charged_outgoing=spin.final.charged.continued;
    const auto interference=point.loop.continued.finite.real();
}
```

Supply twice the physical helicities in order, incident fermion and
antifermion followed by outgoing fermion and antifermion. The inputs to
`evaluate` are $s$ in GeV$^2$ and the cosine of the scattering angle at
zero azimuth. Use positive external masses above threshold, an interior
angle and zero widths away from the neutral poles. The example uses
model 1 with diagonal quark mixing. No massless electron limit is taken.

Select `incident` and `outgoing` to separate the two corrected vertices.
Alternatively, `neutral` groups Z and Higgs loops and `charged` groups W
loops. Each grouping sums to `loop`. Use `spin.initial` and `spin.final`
when you need the signed amplitude on a particular line in just one
sector. At fixed helicity `born` is the signed tree. For the whole point
it is the averaged tree square and the other entries are
$2\overline{B^*V}$, averaged over incident spins and summed over final
spins and colors. The real part is the interference. The imaginary part
is useful in testing the loop integrals. Each numerical term has `uv`,
`ir` and `finite` complex coefficients.

For the example above the real interference at $\mu=M_Z$ is

| Member | Meaning | UV coefficient | Finite part |
| --- | --- | ---: | ---: |
| `projected` | Both fermion denominators retained | $0.00005553188$ | $0.00066004131$ |
| `first` | Left denominator canceled | $-0.00014374472$ | $-0.00007782966$ |
| `second` | Right denominator canceled | $-0.00014374472$ | $-0.00007782966$ |
| `both` | Only the boson denominator remains | $0.00004110588$ | $0.00005999137$ |
| `total` | Sum with four-dimensional spin contractions | $-0.00019085168$ | $0.00056437336$ |
| `rational` | Finite change from the angular contractions | $0$ | $-0.00001442600$ |
| `continued` | Sum including that change | $-0.00019085168$ | $0.00054994736$ |

## Run the example

Use the [native build](../../csource/README.md). The formula writer
needs only the ordinary symbolic build. Numerical evaluation requires
`HEPCAT_SM_PAIR` with [COLLIER](SM-pair-integrals.md). Set `b` to the
build directory and run from the repository root.

```sh
"$b/hepcat-loop-formulas" models sm vertex.e.t.-+-+.continued latex > "$b/vertex.tex"
"$b/hepcat-loop-formulas" models sm vertex.e.t.-+-+.continued mathematica > "$b/vertex.wl"
"$b/hepcat-sm-loop" models pairs --weak-vertices
"$b/hepcat-sm-loop" models pairs --spinas "$b/project"
```

In the selector use a member in the table for both lines together.
Use `tree` for the tree or `incident`, `outgoing`, `neutral` or `charged`
for the corresponding `total` before the finite change. The integral
arguments are displayed by `LoopPairC`, `LoopPairB` and `LoopTadpole`.
In the [linked SPINAS project](SM-pair-spinas.md#inspect-a-weak-vertex-on-either-fermion-line)
use `weak_vertices()` or run `pair-run --weak-vertices models 500 0.3`.

## How the cancellation works

For the left and right momenta $q,p$ along the corrected fermion line,
write $r=q-k$ and $t=p-k$. The two internal fermions have mass $m$.
Their spin sums give a momentum insertion or $m$. At either end of
the massive vector, $r\bar r=m^2+(r^2-m^2)$ or its counterpart for $t$
can cancel a denominator. The left and right remainders carry opposite
signs. When either one is used, keep the original central insertion.

In the remaining term the exchanged Z supplies $r-t$. Moving this
momentum through the two remaining spin sums gives the mass difference
at the center and two further cancellations. One proportional to
$r^2-m^2$ leaves the right spin sum, the other to $-(t^2-m^2)$ leaves
the left spin sum. This ordering assigns each term once. No gauge
parameter or numerical fit enters the construction.

The external spinors have two components. The tensor integrals use
$D=4-2\epsilon$. For the continued numerator, a contraction around a
vector multiplies it by $2-D$ with the adjugate, while a contraction
around a scalar gives $D$. In the triangle the metric coefficient has
UV residue $1/4$. An outer vector can give a second contraction. The
single cancellations at the central Z can also leave a contraction
with bubble UV residues $B_0=1$ and $B_1=-1/2$. The term with both
denominators canceled leaves no angular contraction. `rational` keeps
only the finite product of the order-$\epsilon$ factors and the poles.

## Checks

```sh
ctest --test-dir "$b" -R '^sm_(weak_vertex_formula|weak_vertex_cli|pair_weak_vertex|pair_spinas)$' --output-on-failure
```

The [independent Feynman calculation](../../tests/checks/ew-weak-vertex-reference/README.md)
checks the signed projected and restored terms on both lines, including
the UV residues and imaginary parts. It uses higher precision COLLIER
integrals. A separate angular check determines the finite change from
the UV polynomial without a tensor library. [MadLoop](../../tests/checks/ew-weak-vertex-madloop/README.md)
checks the projected numerator with local rational and counterterm
vertices disabled. Its reduction is independent of COLLIER. The
comparison covers both real and imaginary projections, with model
masses and a diagnostic increase of the electron and Yukawa masses
to 35 GeV. No validation code enters the constructor.
