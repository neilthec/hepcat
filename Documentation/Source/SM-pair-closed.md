# Closed fermion loops in massive pair production

Use a charged lepton beam and a distinct charged fermion pair. With SM
model 1, HEPCAT retains all nine charged masses and Yukawa couplings,
three massless neutrinos and unit quark mixing. The widths are zero.
This part of the calculation uses the on-shell masses and the electric
charge at zero momentum. It rejects an exactly massless charged flavor,
since that would require a different charge prescription.

## Run the example

From the checkout root, using the native [build prerequisites](../../csource/README.md),

```sh
b=tests/results/closed-pair
cmake -S csource -B "$b" -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=ON
cmake --build "$b" --target hepcat-loop-formulas hepcat-sm-loop test_sm_pair_closed -j2
"$b/hepcat-sm-loop" models pairs --closed
"$b/hepcat-loop-formulas" models sm closed.e.t.-+-+.loop latex > "$b/closed.tex"
"$b/hepcat-loop-formulas" models sm closed.e.t.-+-+.loop mathematica > "$b/closed.wl"
ctest --test-dir "$b" -R '^sm_(pair_closed|closed_formula|closed_rate)$' --output-on-failure
```

These commands work without COLLIER. To add the separate
[photonic correction](SM-pair-virtual.md) use the linked build in the
[SPINAS example](SM-pair-spinas.md). The combined rate contains the
Born term once. It still excludes the other weak corrections and QCD.

## Inspect the expression and evaluate it

```cpp
#include "model.hpp"
#include "sm_pair_closed.hpp"

void example() {
    using namespace hepcat::sm_loop;
    hepcat::model sm("models",1,"SM",4);
    const auto in = model_ew_inputs(sm);
    const std::array<int,4> spins{-1,1,-1,1};
    const auto exact = sew_pair_closed(sm,"e","t",spins);
    const auto zMixing = exact.mixing.latex();
    const auto loop = exact.loop.mathematica();

    const closed_pair process(sm,"e","t",in);
    const long double s = 500.L*500.L;
    const auto coefficients = process.factors(s);
    const auto result = process.evaluate(s,.3L);
    const auto amplitude = result.helicity(spins).loop.finite;
    const auto interference = result.loop.finite.real();
    const auto born = process.born_rate(s);
    const auto correction = process.integrate(s);
}
```

Specify twice the physical helicities in the order incident fermion,
incident antifermion, outgoing fermion, outgoing antifermion. In the
scattering plane `LoopCosTheta` is the cosine of the angle between the
two fermions. `LoopS` is $s$ in GeV$^2$. Select any of `tree`, `photon`,
`mixing`, `weak`, `longitudinal`, `higgs` and `loop` in the formula
command. The C++ tree member is `born`. The `weak` member is the
transverse $Z$ part of the closed-fermion correction only.

The signed amplitudes retain their imaginary parts. For the square we
take $2\,\mathrm{Re}(\mathcal M_0^*\mathcal M_1)$ at each spin, sum over
final colors and spins, and average over the two incident spins on each
beam. Each `ct_value` has separate `uv`, `ir` and `finite` coefficients.
The two rates include the flux and phase space in GeV$^{-2}$. Multiply
by 389379338 for pb. `integrate` returns only the correction.

## How the insertion works

Close the two open three-point ends for each pair of adjacent flavors.
If the chiral coefficients of the ends are $(l,r)$ and $(L,R)$, the
momentum and mass traces give $4(lL+rR)$ and $2(lR+rL)$, respectively.
The model supplies the charges and color multiplicity. The planner
supplies the allowed neutral closures and both partners at charged
ends. The charged-current insertion enters the $W$ mass subtraction.

The symbolic expressions retain the three moments `LoopB0`, `LoopB1`,
`LoopB2` with arguments $(s,a,b)$ and `LoopRealPart` for the pole
subtractions. Here $a,b$ are squared masses. For $j=0,1,2$ the moment is

$$
 B_j(s,a,b)=\int_0^1 dx\, x^j \left[
 \Delta_{\rm UV}+\log\frac{\mu^2}{(1-x)a+xb-x(1-x)s-i0}\right].
$$

The real part of each mass shift is subtracted at its own pole. The
field shifts of the two ends cancel those on the internal link.
The transverse mixing term includes both orders of the two distinct
currents with a common $1/(s-M_Z^2)$. The longitudinal coefficient
multiplies a product of axial ends contracted with the unit time
matrix in the center-of-mass frame. For an elastic crossed pair, the
unit spatial matrix instead has entries $\sin(\theta/2)$,
$-\cos(\theta/2)$, $-\cos(\theta/2)$ and $-\sin(\theta/2)$.
These expressions keep even the individual projections free of
inverse transfer factors. The exported sum combines the two terms. It uses the coefficient of the two momentum insertions
described in [the massive-link contraction](SM-charged-boson.md).
A photon end gives $\Pi_T=sH$ by current conservation. The mixed
insertion therefore has only the $Z$ denominator.
The terms in the Higgs self-energy independent of $s$ cancel in its pole subtraction. The charge, weak
angle and vacuum expectation value shifts are fixed by the same
two-point sewing. The five [subtracted coefficients and their independent
checks](../../tests/checks/ew-closed-pair-reference/README.md) give
the full formulas. `electroweak::fermion_values` evaluates just the
two projections without requesting their slopes. At an internal pair
threshold the projections may be finite even when the slope is singular.

After summing spins the correction is quadratic in the cosine. Two
Gauss nodes integrate it exactly in exact arithmetic. No photon phase
space enters this part. At the model point the numerical results are

| Energy (GeV) | Born (pb) | Closed fermions (pb) | Born + photonic + closed fermions (pb) |
| ---: | ---: | ---: | ---: |
| 400 | 0.66769169 | 0.10493082 | 0.67875907 |
| 500 | 0.58428622 | 0.09663673 | 0.66470506 |
| 750 | 0.30300025 | 0.05436794 | 0.37990150 |

## Independent checks

The [regression](../../tests/checks/sm-pair-closed.cpp) checks all
16 symbolic helicities, shifts the common UV constant, doubles the
dimensional scale and independently integrates the angular dependence.
It compares the five complex coefficients and eight on-shell shifts
with the conventional calculation at three energies and two mass settings.

For the [MadLoop comparison](../../tests/checks/ew-fermion-pair-madloop/README.md)
we generated the bare Feynman diagrams and rational terms in a private
model. Its separate on-shell subtraction uses the same masses as the
sewn amplitudes. The stock light-flavor counterterms assume several
massless fermions. Each of the photon-only and full neutral comparisons
covers 63 points with the model lepton masses and 21 with a diagnostic
35 GeV electron mass. The largest finite difference was below
$4.1\times10^{-16}$ of the Born square. This checks a spin-averaged
interference at fixed kinematics. The table contains HEPCAT integrals.
