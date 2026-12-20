# The renormalized weak amplitude for two charged pairs

Use this calculation for a massive charged lepton and its antiparticle
annihilating to a different charged fermion and its antiparticle. It
retains both external masses, the fermion partner on a charged link and
the Higgs couplings. The quark mixing matrix is the identity. Use the
elementary amplitudes of model 1 with positive charged masses and zero
widths. The charge is defined in the Thomson limit. The example uses the
real on-shell mass and residue conditions, including for an external top.

## Get a formula before doing a numerical calculation

Build the `hepcat-loop-formulas` target from `csource`. No numerical
integral library is needed for this step. From the repository root run

```sh
b=tests/results/build
"$b/hepcat-loop-formulas" models sm weakpair.e.t.-+-+.loop latex > "$b/top.tex"
"$b/hepcat-loop-formulas" models sm weakpair.e.t.-+-+.loop mathematica > "$b/top.wl"
```

The signs are twice the physical helicities of the incoming lepton,
incoming antilepton, outgoing fermion and outgoing antifermion in that order.
The outgoing fermion lies in the incident scattering plane at zero azimuth.
These are signed amplitudes for one matching color. The overall common
factor of $i$ has been removed. Use the last word in the selector to choose
`born`, `bosonic`, `external`, `boxes`, `fermion_vertex`, `boson_vertex`,
`closed` or their one-loop sum `loop`.

```cpp
#include "model.hpp"
#include "sm_pair_weak.hpp"

using namespace hepcat::sm_loop;
hepcat::model sm("models",1,"SM",4);
const std::array<int,4> h{-1,1,-1,1};
const auto form=sew_pair_weak(sm,"e","t",h);
const auto latex=form.loop.latex();
const auto wl=form.loop.mathematica();
```

The result is a sum over explicit integral moments. `LoopS` is the squared
center-of-mass energy and `LoopCosTheta` is the angle cosine measured from
the incoming lepton to the outgoing fermion. `LoopB0`, `LoopB1` and `LoopB2`
are logarithmic moments with weights $1,x,x^2$. A `Prime` differentiates
with respect to the first argument, which is the squared transfer.
`LoopTadpole` takes a squared mass. `LoopRealPart` implements a real
subtraction at a pole. The [tensor coefficients](SM-pair-integrals.md)
`LoopPairB`, `LoopPairC` and `LoopPairD` specify the number of links. The
first two indices are $(-1,-1)$ for the metric, $(0,0)$ for the scalar,
$(i,0)$ for one momentum and $(i,j)$ for a momentum pair. Keep $D=4-2\epsilon$
inside the coefficients until after multiplication by the poles. For
example, the one-link average $1/D$ supplies a finite $1/8$ times the
pole. The external spinors are four-dimensional.

## Evaluate and export

With the [pair integration library](SM-pair-integrals.md) enabled, link
`hepcat_sm_pair`. The same expression can be evaluated at different inputs.
Stay above both pair thresholds, away from poles and branch points, with
$-1<\cos\theta<1$. Energies and masses are in GeV.

```cpp
const auto in=model_ew_inputs(sm);
const auto replay=evaluate_pair_weak(form.loop,sm,in,500.L*500.L,0.3L);
const weak_pair process(sm,"e","t",in);
const auto point=process.evaluate(500.L*500.L,0.3L);
const auto signed_value=point.helicity(h).loop;
const auto interference=point.loop.finite.real();
```

Compare `replay.finite` and `signed_value.finite`. The first reads the
coefficients and integral arguments of the formula. The second evaluates
all 16 spin amplitudes directly. Each has `uv`, `ir` and `finite` members.
The point also reports $2\overline{B^*V}$ with the incident spin average
and the final color and spin sums. Its real part is the virtual
interference. For an executable example run
`hepcat-sm-loop models pairs --weak`. The [generated SPINAS
project](SM-pair-spinas.md#inspect-the-combined-weak-correction) exposes
`weak_result()` and `pair-run --weak models 500 0.3`. It links to HEPCAT and
COLLIER. The symbolic export and the compiled evaluation use the same
tree ends without parsing each other's output.

| Outgoing fermion | Born square | Weak interference including closed loops |
| --- | ---: | ---: |
| Top | 0.03023950011 | 0.002309625406 |
| Bottom | 0.01556463337 | 0.0006372157432 |
| Muon | 0.01638875780 | 0.002005817421 |

These point values use $\mu=M_Z$, $\sqrt{s}=500$ GeV and $\cos\theta=0.3$.
Do not add the closed-fermion correction again. Photons on the open lines,
real radiation, QCD, decays of the top and phase-space integration are
outside this result. The [photonic inclusive rate](SM-pair-virtual.md)
remains separate.

## How the terms fit together

1. Sew the [two weak exchanges](SM-pair-weak-box.md) and keep all four
   terms, including both inverse-link contractions. Use the continued
   [two-fermion](SM-pair-weak-vertex.md) and [two-boson](SM-pair-boson-vertex.md)
   vertex products on each line. Their finite angular terms are already
   present.
2. For the bosonic two-point insertions sew both the two-link and the
   local products. Preserve the transverse and parallel $ZZ$ projections.
   The field shifts of an internal exchange cancel between its two ends
   and its insertion. Apply the same five coefficients as for the
   [closed fermions](SM-pair-closed.md) with bosonic moments and shifts.
   Include $s_W\operatorname{Re}T_{\gamma Z}(0)/(c_W M_Z^2)$ in the
   fractional charge shift. The charged mass subtraction retains the
   photon contribution to the $W$ pole.
3. For a vector end with chirality $i$, each external spinor contributes
   one half of the field shift $\delta Z_i$. At a scalar end use
   $(\delta Z_L+\delta Z_R)/2+\delta m/m$. Vary the Yukawa mass at fixed
   external spinors and momenta. The variation of $v$ already belongs to
   step 2. All three fermion variations here are weak only.
4. Add the separately subtracted closed fermions once. Keep the complex
   amplitude at the scattering energy. Check cancellation of the poles
   for each spin assignment before forming the interference.

## Checks

Run `ctest --test-dir "$b" -R 'sm_pair_weak|sm_weak_replay|sm_pair_spinas' --output-on-failure`
after building the corresponding tests. The replay checks the Born
amplitude, six loop contributions and the sum for 48 helicity formulas
at two sets of inputs. A second test doubles the scale in nine channels
and checks the change of every component against its UV coefficient.

The [independent signed calculation](../../tests/checks/ew-pair-weak-reference/README.md)
uses conventional Feynman rules and shares the COLLIER integral library.
It checks 288 complex helicity amplitudes including closed fermion loops.
The [MadLoop comparison](../../tests/checks/ew-pair-weak-madloop/README.md)
uses a separate tensor reduction and independently evaluated on-shell
counterterms. The unmodified light-fermion counterterms would be inconsistent
with the retained masses. Both the raw and converted imaginary projections
are kept for a top pair. The conversion follows from the open $Wb$ channel
and affects only the validation convention. No reference amplitude or
counterterm enters the HEPCAT calculation.

The real interference is also tested as a sum over both MadLoop
calculations, including closed loops, at 105 points. There are 63 with
the model masses and 42 with a diagnostic 35 GeV incident mass.
The generated top and bottom SPINAS programs repeat the 42 model-mass
points for these two channels directly. See the raw tables for the
individual terms and the external top convention.
