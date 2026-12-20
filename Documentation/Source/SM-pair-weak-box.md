# Massive weak corrections joining two fermion pairs

A charged lepton and its antiparticle annihilate into a different
charged fermion and its antiparticle. The tree includes the photon,
$Z$ and Higgs. This example computes the weak contribution retaining
both internal fermions and both massive bosons. Products with an
internal photon are in the [photonic calculation](SM-pair-virtual.md).
Closed fermions are [separate](SM-pair-closed.md).

The separation of the weak products depends on how one assigns the
terms that cancel a denominator. This result alone is gauge dependent.
Do not add it to an inclusive cross section without the corresponding
lower-point products and subtractions.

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
}
```

The signs specify twice the physical helicities of the incoming fermion,
incoming antifermion, outgoing fermion and outgoing antifermion.
The input is $s$ in GeV$^2$ followed by the cosine of the angle between
the incident and final fermions. The azimuth is zero. Use positive
external masses, open two-body kinematics, zero widths, diagonal quark
mixing and an interior angle. Identical incoming and outgoing species
would require another fermion pairing.

The returned parts are `born`, `neutral`, `charged` and `loop`.
At fixed helicity they give the signed tree and three complex corrections,
the last being the sum of the first two loop parts. At the point level
they give the tree square and $2\operatorname{Re}(B^*V)$ for each part,
summed over final spins and colors and averaged over incident spins.
These numbers are dimensionless. There is no flux or phase space.
At the point above they are $0.0302395001$, $-0.0000660759$,
$-0.0033057005$ and $-0.0033717763$.

## Run and export

Use the [native build](../../csource/README.md). Symbolic output needs
only the ordinary build. For the pointwise calculation enable
`HEPCAT_SM_PAIR` with [COLLIER](SM-pair-integrals.md).
From the repository root set `b` to the build directory and run

```sh
"$b/hepcat-loop-formulas" models sm weakbox.e.t.-+-+.loop latex > "$b/weak.tex"
"$b/hepcat-loop-formulas" models sm weakbox.e.t.-+-+.charged mathematica > "$b/charged.wl"
"$b/hepcat-sm-loop" models pairs --weak-boxes
"$b/hepcat-sm-loop" models pairs --spinas "$b/project"
```

Use `tree`, `neutral`, `charged` or `loop` at the end of the formula
request. The symbols `LoopS` and `LoopCosTheta` set the external point.
The function `LoopPairD` specifies the [tensor coefficients](SM-pair-virtual.md)
with their full invariant and mass arguments. See the
[generated SPINAS example](SM-pair-spinas.md#inspect-the-weak-four-link-terms)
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
We keep the terms with four denominators here. The regression tests
the full identity, including the canceled term, before testing the
four-denominator part. The mass product on an exchanged vector adds the
two divergences multiplied together and divided by the squared boson mass.
A scalar joins the opposite spinor ends with the Yukawa couplings.

Compare against the [independent Feynman calculation](../../tests/checks/ew-weak-box-reference/README.md)
and [MadLoop](../../tests/checks/ew-weak-box-madloop/README.md) with

```sh
ctest --test-dir "$b" -R '^sm_(weak_box_formula|weak_box_cli|pair_integrals|pair_weak_box|pair_spinas)$' --output-on-failure
```

The checks include a diagnostic 35 GeV electron with its Yukawa coupling
changed consistently. The standard MadLoop output tests the real
interference. A separate validation executable projects the imaginary
part before the final real projection. It tests the absorptive term
that drops out of the interference with a real tree amplitude.
