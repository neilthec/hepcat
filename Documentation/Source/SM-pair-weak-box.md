# Massive weak corrections joining two fermion pairs

A charged lepton and its antiparticle annihilate into a different
charged fermion and its antiparticle. The tree includes the photon,
$Z$ and Higgs. This example joins the two fermion lines with
two massive bosons and keeps the terms produced when either or both
fermion denominators cancel. Products with an
internal photon are in the [photonic calculation](SM-pair-virtual.md).
Closed fermions are [separate](SM-pair-closed.md).

The sewing uses the two-component spin sums in model 1. It requires no
gauge parameter. These products have an ultraviolet pole. The remaining
weak contributions and counterterms are needed for a physical rate.
The inclusive calculation excludes the entire set.

## Get the signed amplitude

```cpp
#include "model.hpp"
#include "sm_pair_weak_box.hpp"

void example() {
    using namespace hepcat::sm_loop;
    hepcat::model sm("models",1,"SM",4);
    const std::array<int,4> spins{-1,1,-1,1};
    const auto exact=sew_pair_weak_boxes(sm,"e","t",spins);
    const auto neutral=exact.neutral.latex();
    const auto both=exact.loop.mathematica();

    weak_box_pair pair(sm,"e","t",model_ew_inputs(sm));
    const auto point=pair.evaluate(500.L*500.L,.3L);
    const auto signed_amplitude=point.helicity(spins).loop.finite;
    const auto interference=point.loop.finite.real();

    const auto full=sew_pair_weak_products(sm,"e","t",spins);
    const auto two_denominators=full.charged.both.latex();
    const auto all_terms=full.loop.total.mathematica();
    const auto products=pair.products(500.L*500.L,.3L);
    const auto signed_total=products.helicity(spins).loop.total;
    const auto uv=products.loop.total.uv.real();
    const auto finite=products.loop.total.finite.real();
}
```

The signs specify twice the physical helicities of the incoming fermion,
incoming antifermion, outgoing fermion and outgoing antifermion.
The input is $s$ in GeV$^2$ followed by the cosine of the angle between
the incident and final fermions. The azimuth is zero. Use positive
external masses, open two-body kinematics, zero widths, diagonal quark
mixing and an interior angle. Identical incoming and outgoing species
would require another fermion pairing.

For `sew_pair_weak_boxes` and `evaluate`, the returned parts are `born`, `neutral`, `charged` and `loop`.
At fixed helicity they give the signed tree and three complex corrections,
the last being the sum of the first two loop parts. At the point level
they give the tree square and $2\operatorname{Re}(B^*V)$ for each part,
summed over final spins and colors and averaged over incident spins.
These numbers are dimensionless. There is no flux or phase space.
At the point above they are $0.0302395001$, $-0.0000660759$,
$-0.0033057005$ and $-0.0033717763$.

For `sew_pair_weak_products` and `products`, select `neutral`, `charged`
or their sum `loop`, then one of the following. These numbers give
the spin-averaged real interference at the same point and scale $M_Z$.

| Member | Canceled denominator | UV residue | Finite part |
| --- | --- | ---: | ---: |
| `four` | Neither | 0 | $-0.00337177634$ |
| `upper` | Incident | $0.00168477351$ | $-0.00000724561$ |
| `lower` | Outgoing | $8.91\times10^{-15}$ | $1.09\times10^{-13}$ |
| `both` | Both | $-0.0165710989$ | $0.0141950322$ |
| `total` | Sum | $-0.0148863253$ | $0.0108160103$ |

Before taking the real part, `products` retains the complex spin sum
$2\overline{B^*V}$. Its imaginary part tests the cuts. At fixed helicity,
`products.helicity(spins)` gives the signed amplitude without the tree
interference or spin and color weights. The UV residue, IR residue and
finite coefficient are `uv`, `ir` and `finite`.

## Run and export

Use the [native build](../../csource/README.md). Symbolic output needs
only the ordinary build. For the pointwise calculation enable
`HEPCAT_SM_PAIR` with [COLLIER](SM-pair-integrals.md).
From the repository root set `b` to the build directory and run

```sh
"$b/hepcat-loop-formulas" models sm weakbox.e.t.-+-+.loop latex > "$b/weak.tex"
"$b/hepcat-loop-formulas" models sm weakbox.e.t.-+-+.charged mathematica > "$b/charged.wl"
"$b/hepcat-loop-formulas" models sm weak.e.t.-+-+.total latex > "$b/total.tex"
"$b/hepcat-loop-formulas" models sm weak.e.t.-+-+.both mathematica > "$b/both.wl"
"$b/hepcat-sm-loop" models pairs --weak-boxes
"$b/hepcat-sm-loop" models pairs --weak-products
"$b/hepcat-sm-loop" models pairs --spinas "$b/project"
```

Use `tree`, `neutral`, `charged` or `loop` for `weakbox`. For `weak`,
use `tree`, `neutral`, `charged` or a member from the table. The latter
members sum both sectors. The symbols `LoopS` and `LoopCosTheta` set the external point.
The functions `LoopPairB`, `LoopPairC` and `LoopPairD` specify the [tensor coefficients](SM-pair-virtual.md)
with their full invariant and mass arguments. See the
[generated SPINAS example](SM-pair-spinas.md#inspect-weak-exchange-between-the-two-fermion-lines)
for the linked numerical project.

## Sewing and checks

The planner selects allowed cycles from elementary constructive
interactions. With two neutral links it generates both orders of the
outgoing fermion line. The charged pair has a single order, fixed by the
charge at each end. The other member of each weak doublet supplies both
the mass in the scalar integral and the mass in the spin sum.

Let $g_L,g_R$ multiply the two spinor products at a vector end.
The momentum directed from the right fermion to the left gives, for the
mass terms in the divergence, $(m_Lg_R-m_Rg_L,m_Lg_L-m_Rg_R)$, with the
momentum convention $p_L-p_R$. The opposite momentum reverses both signs.
Between the two ends on a line we also obtain the determinant of the
internal momentum minus the squared mass. This cancels one denominator.
In `weakbox` we retain only the product with four denominators. The mass product on an exchanged vector adds the
two divergences multiplied together and divided by the squared boson mass.
A scalar joins the opposite spinor ends with the Yukawa couplings.

For `weak`, write each line as $H+dQ$ with $d=\det(r)-m^2$.
The incident and outgoing lines carry subscripts $i$ and $f$.
Suppressing the two common boson denominators, the result is

$$
\frac{H_iH_f}{d_i d_f}+\frac{Q_iH_f}{d_f}
+\frac{H_iQ_f}{d_i}+Q_iQ_f.
$$

If both ends of a line have momentum insertions, contract the left one
first. In its remainder retain the original right momentum. Only the
projected left insertion enters the second remainder. Each product is
then at most quadratic in the loop momentum. Cancel the inverse factors
before projecting the remaining tensor moments onto the four-dimensional
external spinors. The integrals use dimensional regularization.

Compare against the [independent Feynman calculation](../../tests/checks/ew-weak-box-reference/README.md)
and [MadLoop](../../tests/checks/ew-weak-box-madloop/README.md) with

```sh
ctest --test-dir "$b" -R '^sm_(weak_(box|product)_(formula|cli)|pair_integrals|pair_weak_(box|products)|pair_spinas)$' --output-on-failure
```

The checks include a diagnostic 35 GeV electron with its Yukawa coupling
changed consistently. The standard MadLoop output tests the real
interference. A separate validation executable projects the imaginary
part before the final real projection. It tests the absorptive term
that drops out of the interference with a real tree amplitude.

For the three extra terms the [separate Feynman calculation](../../tests/checks/ew-weak-lower-reference/README.md)
divides the unreduced polynomials on each line and tests the signed UV
and complex finite coefficients. Both calculations use COLLIER. MadLoop
directly tests the four-denominator projection. For bottom and muon
production we also integrate [MadGraph trees over physical intermediate spins](../../tests/checks/ew-weak-lower-madloop/README.md).
Subtracting the MadLoop projection tests the imaginary part of the three
extra terms together. This last check cannot determine their real parts or
their UV residues.
