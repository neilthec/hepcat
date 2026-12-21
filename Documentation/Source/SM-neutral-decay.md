# Neutral chiral decays in model 1

Use the model masses for the three charged leptons inside the neutrino
vertices. The external neutrinos have no mass and one physical helicity
each. The on-shell charge is defined at zero momentum, the weak mixing
angle by the pole masses, and all widths are zero. We keep the absorptive
part of the proper vertex and use the real on-shell field factors.

~~~sh
b="$PWD/tests/results/build"
t="$PWD/tests/results/neutral"
cmake -S csource -B "$b" -DCMAKE_BUILD_TYPE=Release -DSPINAS_ROOT="$PWD/../spinas"
cmake --build "$b" --target hepcat-sm-loop hepcat-loop-formulas test_sm_neutral_decay test_sm_decay_selection -j2
"$b/hepcat-loop-formulas" models sm decay.Z.ne.loop latex
"$b/hepcat-loop-formulas" models sm decay.Z.nl.loop mathematica
"$b/hepcat-loop-formulas" models sm decay.h.nm.Nm plain
"$b/hepcat-sm-loop" models neutral-decays --spinas "$t"
cmake -S "$t" -B "$t/build" -DHEPCAT_BUILD="$b" -DSPINAS_ROOT="$PWD/../spinas"
cmake --build "$t/build" -j2
"$t/build/neutral-run" models
ctest --test-dir "$b" -R '^sm_(decay_selection|neutral_decay|neutral_decay_spinas)$' -V
~~~

### Symbolic amplitudes

Use `sew_neutral_decay(sm,"ne")` with model 1 and the elementary three-
and four-point interactions. For the signed amplitudes use `born`,
`vertex`, `shift` and `loop`. For the chiral coefficients use `current`.
The loop is the sum of the proper vertex and the shift. With the analytic
ordering neutrino, antineutrino, Z, the Born factor is

$$
 -\frac{e}{\sqrt{2}M_Ws_W}\langle31\rangle[23].
$$

The unique chiral bracket product multiplies the relative change in the
left coefficient. In the scalar integrals set the transfer to the squared
Z mass. For the physical decay the outgoing neutrino crosses into leg 2,
the outgoing antineutrino into leg 1. Crossing reverses the angle spinor
of leg 1. The generated header uses the symmetrized SPINAS spinors of the Z
in its rest frame. For example,

~~~cpp
#include "neutral.hpp"
const neutral_project::decay z(sm,"ne");
const auto x=z.amp(-2,-1,1,0.6L);
const auto width=z.reduced().inclusive_width;
~~~

The first three arguments are twice the physical helicities in parent,
neutrino, antineutrino order. The last required argument is the cosine of
the neutrino direction relative to the spin axis. An optional azimuth
is in radians. The returned object contains the complex tree, UV pole,
IR pole and finite amplitude. The decay is neutral, so no real-photon
correction is needed at this order.

### Independent tests

The [signed reference](../../tests/checks/neutral-massive-reference/)
uses separate two-component Feynman products. The [MadLoop test](../../tests/checks/neutral-massive-madloop/)
keeps the proper masses in both the numerator and the independently
calculated on-shell shifts. We test the complex interference at two
directions and two scales, including the unphysical Dirac slots as zero
controls. A different phase choice in the two spin bases cancels in this
product.

The same project contains the [five exact on-shell zeros](SM-decay-selection.md).
Their [independent polynomial check](../../tests/checks/neutral-decay-zero-reference/)
and [native loop-induced checks](../../tests/checks/neutral-decay-zero-madloop/)
start without the HEPCAT selection test. The latter retain the complex
coefficients before color normalization. No relative error is defined
against an exact zero. The tests bound the absolute residual and preserve
each raw value. The zero does not constrain an off-shell vertex.
