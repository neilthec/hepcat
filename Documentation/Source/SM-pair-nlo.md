# Electroweak cross sections for two different charged pairs

For a massive charged lepton and its antiparticle annihilating to another
charged fermion pair, we can now calculate the signed virtual amplitude
and integrate the cross section with one additional real photon. We use
the elementary spinor amplitudes of model 1, the Thomson charge, diagonal
quark mixing, real on-shell masses and zero widths. The final particles
are stable. The calculation excludes identical flavors in the two pairs,
QCD corrections, real weak bosons and decays.

## Obtain the expression

From the root of the checkout, use the `hepcat-loop-formulas` target.
The symbolic calculation needs no numerical loop library.

```sh
b=tests/results/build
"$b/hepcat-loop-formulas" models sm ewpair.e.t.-+-+.loop latex > "$b/top.tex"
"$b/hepcat-loop-formulas" models sm ewpair.e.t.-+-+.loop mathematica > "$b/top.wl"
"$b/hepcat-loop-formulas" models sm radiation.e.t.total mathematica > "$b/real.wl"
"$b/hepcat-loop-formulas" models sm radiation.e.t.pole latex > "$b/soft.tex"
```

The four signs give twice the physical helicities in the order
$e^-,e^+,t,\bar t$. The azimuth is zero and we omit the common factor of
$i$. The amplitude has one matching color. Choose `born`, `photonic`,
`weak` or `loop` for each spin choice. The last is the sum of the two
virtual corrections. The [weak amplitude](SM-pair-weak.md) includes all
closed fermion insertions and their counterterms. The
[photonic part](SM-pair-virtual.md) includes the two external charged
lines and their interference. HEPCAT checks that both constructions give
the same Born expression before adding them.

```cpp
#include "model.hpp"
#include "sm_pair_nlo.hpp"

using namespace hepcat::sm_loop;
hepcat::model sm("models",1,"SM",4);
const std::array<int,4> h{-1,1,-1,1};
const auto form=sew_pair_nlo(sm,"e","t",h);
const auto tex=form.loop.latex();
const auto wolfram=form.loop.mathematica();
const auto radiation=sew_two_mass_photon(sm,"e","t");
const auto real_square=radiation.real.total.mathematica();
const auto pole=radiation.soft_pole.latex();
```

The five-leg expression is the spin-summed and averaged real square.
Its soft pole multiplies a four-leg phase space. We add their integrated
contributions to the virtual interference at the cross section level.
The individual finite pieces depend on the subtraction convention.

## Evaluate or integrate

For numerical evaluation enable `HEPCAT_SM_PAIR` as in the
[integral example](SM-pair-integrals.md). Use $s$ in GeV$^2$ and the
cosine of the scattering angle between the two fermions.

```cpp
const auto in=model_ew_inputs(sm);
const long double s=500.L*500.L;
const auto value=evaluate_pair_nlo_expression(form.loop,sm,in,s,0.3L);
const weak_pair pair(sm,"e","t",in);
const auto point=evaluate_pair_nlo(pair,s,0.3L);
const auto spin=point.helicity(h);
const auto rate=integrate_pair_nlo(pair,s,48);
const long double pb=rate.inclusive*389379338.L;
```

Compare `value.finite` and `value.ir` with `spin.loop.finite` and
`spin.loop.single_pole`. These are complex numbers. The ultraviolet
coefficient `value.uv` should vanish. The spin average `point.virt`
is $2\operatorname{Re}\overline{\mathcal M_0^*\mathcal M_1}$ with
the final spins and colors summed. The integrated results have units
of GeV$^{-2}$. The cross section is

```cpp
rate.born + rate.photonic.finite + rate.weak + rate.real.finite
```

This is `rate.inclusive`. In particular, `rate.virt.finite` already
contains `rate.weak`. Check the sum of the `single_pole` members of
`rate.virt` and `rate.real` before dropping the regulator.

### Radiative return

For a photon of energy $E_\gamma$, the invariant mass squared of the
two outgoing fermions is $s-2\sqrt{s}E_\gamma$. If the mass can pass
through $M_Z$ or $M_h$ the zero-width integral is singular. The program
rejects that interval. For example, to keep bottom pairs above 200 GeV,

```cpp
const weak_pair bottom(sm,"e","b",in);
const auto bb=integrate_pair_nlo(bottom,s,48,200.L);
```

The fourth argument is a minimum mass in GeV. A zero uses the physical
threshold. We apply the same upper photon energy in the integrated
subtraction and the finite remainder. The pole is independent of this
upper limit. All angles are accepted. The default Gauss order is 32
(allowed range 8 through 256). Increase it to check convergence. We
resolve both ends of the weak integral using $|\cos\theta|=1-t^3$.
For virtual photons we subdivide the interval in
$\operatorname{atanh}(\beta_i\beta_f\cos\theta)$, where the two speeds
refer to the two-body center of mass.

Run `hepcat-sm-loop models pairs --ew-rate` for nine examples. The
[linked SPINAS project](SM-pair-spinas.md) supports `pair-run --ew`
and `pair-run --ew-rate`. At 500 GeV the cross sections in pb are

| Pair | Minimum mass (GeV) | Born | Virtual photon | Real photon | Weak | NLO |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Top | 345 | 0.58428622 | 0.44629495 | -0.46251284 | 0.04874016 | 0.61680849 |
| Bottom | 200 | 0.40147047 | 0.31454235 | -0.24419671 | 0.02842842 | 0.50024452 |
| Muon | 200 | 0.45723036 | 0.47479176 | -0.40070486 | 0.06555109 | 0.59686836 |

## Independent checks

* The [signed test](../../tests/checks/sm-ew-virtual.cpp) compares
  [288 two-component Feynman amplitudes](../../tests/checks/ew-pair-nlo-reference/README.md)
  with the virtual result. The largest absolute finite difference
  was $6.44\times10^{-14}$. Both calculations use COLLIER. We
  separately evaluate the symbolic amplitudes and resolved real squares.
* The [rate test](../../tests/checks/sm-ew-rates.cpp) uses independent
  [MadLoop weak integrals](../../tests/checks/ew-pair-nlo-madloop/README.md)
  and [MadLoop and MadGraph photonic integrals](../../tests/checks/ew-pair-nlo-photon/README.md).
  These use matched massive on-shell counterterms and independent
  quadrature and photon subtraction. The numbers do not come from a
  standard MadEvent run. At 400, 500 and 750 GeV the largest relative
  difference in the nine total rates was $3.99\times10^{-12}$ or less.
  Changing the native order from 24 to 48 gave a maximum shift below
  $7.75\times10^{-10}$ of the Born rate. Neither comparison bounds the
  theoretical uncertainty.
* With the targets built, run
  `ctest --test-dir tests/results/build -R 'sm_ew_|sm_pair_spinas' --output-on-failure`.
  The reference directories give the commands for regenerating the
  independent inputs. They are used only in the tests.

## Model-mass comparison of the charged beams

The three distinct charged lepton pairs and the 18 lepton to quark
channels give 21 annihilation processes. We tested the virtual photon
and weak correction together for all 16 spins at 500 and 800 GeV,
at cosines 0.4 and −0.27 respectively, with scales MZ and 2 MZ.
The [signed Feynman comparison](../../tests/checks/charged-pair-full-reference/)
covers 1,344 complex amplitudes. The [MadLoop comparison](../../tests/checks/charged-pair-full-madloop/)
covers the complex tree interference and 84 averages. It uses separate
massive subtractions, including the absorptive top conversion. We restore
the external squared masses before scalar reduction. Fourteen of the
84 native point and scale combinations failed the soft-pole test.
The raw inputs and the precision replay are separate tests. See the
MadLoop directory for the separate residuals and scripts.

Build test_sm_charged_pair_full with HEPCAT_SM_PAIR enabled and run
~~~
ctest --test-dir "$build" -R '^sm_charged_pair_full' --output-on-failure
~~~
The symbolic test builds all 336 spin expressions and evaluates each
on the four samples. The compiled SPINAS test generates a fresh project
per flavor and scale. We compare virtual amplitudes here. For a quark
pair the [gluon correction](SM-pair-gluon.md) is separate.
