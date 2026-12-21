# Neutrino annihilation into a distinct fermion pair

For $\nu_i\bar\nu_i\to f\bar f$, first ask whether the elementary
interactions allow the two incident fermions to end on different
outgoing lines. A charged partner of $\nu_i$ has a second pairing, as
does an identical neutrino flavor. These require another amplitude.
The single pairing covers 27 families in model 1 with diagonal mixing.

| Final pair | Families | Physical helicities per family |
| --- | ---: | ---: |
| Any quark and its antiquark | 18 | 4 |
| Charged leptons of a different generation | 6 | 4 |
| Neutrinos of a different generation | 3 | 1 |

The last row counts one orientation per pair of generations. All 99
helicity amplitudes use the particle followed by its antiparticle
on both sides. Each spin label is twice the helicity. The incident
neutrino points along the positive third axis and the outgoing fermion
has positive first component in the scattering plane. Only $(-1,+1)$
contributes on each neutrino pair. We keep the physical charged
masses everywhere, including those of charged partners inside the loop.
Widths vanish and the charge is defined at zero momentum transfer.

## From the elementary ends to a signed amplitude

At center-of-mass energy $\sqrt{s}$, set $E=\sqrt{s}/2$,
$p=\sqrt{E^2-m_f^2}$ and let $z$ be the cosine of the outgoing
fermion angle. In `virtual_spin` each outgoing two-component spinor
uses the factors $\sqrt{E+p}$ and $m_f/\sqrt{E+p}$ with the two columns
$$
 \begin{pmatrix} \sqrt{(1+z)/2} \\ \sqrt{(1-z)/2}\end{pmatrix},
 \qquad
 \begin{pmatrix} -\sqrt{(1-z)/2} \\ \sqrt{(1+z)/2}\end{pmatrix}.
$$
For example, the tree amplitude for two distinct neutrino pairs in the
$(-,+,-,+)$ state is
$$
 B=-\frac{e^2}{4s_W^2c_W^2}\frac{s(1+z)}{s-M_Z^2}.
$$
The model supplies the two left-handed $Z$ couplings. There is no
division by four for the initial spin sum. An absent right-handed spin
gives an exact zero before any integral is evaluated.

The weak contribution joins the two external currents through the
two-point products, the corrected ends and the four-end cycles.
We sum the two neutral exchange orders and the allowed charged order.
An inverse internal denominator from contracting a momentum insertion
cancels the corresponding denominator of the integral. The reduced
integrals and rational terms remain in the answer. The same projections
apply to massive lepton beams. With a neutrino beam there is no scalar
Born interaction and hence no relative mass counterterm for that
interaction. The prescription omits this term before dividing by a mass.

The tree photon coupling of the neutrino vanishes. Its charged partners
still generate a photon current at one loop. This induced current and
the mixed neutral two-point term are retained in `weak`. The extra
`photonic` term is the virtual photon on the outgoing open line.
It vanishes for a final neutrino pair. With a charged final fermion,
the complex infrared pole of the amplitude is
$$
 V_{\mathrm{IR}} =
 B\,\frac{\alpha Q_f^2}{4\pi}
 \left[\frac{1+\beta^2}{\beta}
 \left(2\operatorname{arcosh}\frac{\sqrt{s}}{2m_f}-i\pi\right)-2\right],
 \qquad \beta=\sqrt{1-4m_f^2/s}.
$$
This pole makes real photon emission necessary for a cross section.
For a quark pair the [strong correction](SM-pair-gluon.md) is available
separately. Neither real radiation nor the strong correction is part
of `loop`.

## Symbolic output and replay

Use the elementary model. The symbolic constructor links to
`hepcat_sm_loop`. For numerical integration of its tensor moments, build
HEPCAT with `HEPCAT_SM_PAIR=ON` and link to `hepcat_sm_pair`.

~~~cpp
#include "model.hpp"
#include "sm_neutral_pair.hpp"

using namespace hepcat::sm_loop;
const hepcat::model sm("models", 1, "SM", 4);
const auto in = model_ew_inputs(sm);
const auto x = sew_neutral_pair(sm, "ne", "t", {-1,1,-1,1});
const auto tex = x.loop.latex_compact();
const auto wl = x.loop.mathematica_compact();
const auto replay = evaluate_pair_nlo_expression(x.loop, sm, in, 500.L*500, .4L);
const neutral_pair process(sm, "ne", "t", in);
const auto point = process.evaluate(500.L*500, .4L);
const auto state = point.helicity({-1,1,-1,1});
~~~

The amplitude stores the ordered external masses. `LoopS` and
`LoopCosTheta` are the kinematic arguments and `LoopEpsilon` is the
expansion variable. `x.born`, `x.weak`, `x.photonic` and `x.loop` are
ordinary `amp_expression` objects. `state.loop` contains the complex
`uv`, `ir` and `finite` coefficients for one matching final color.
`point.virt` gives $2\sum B^* V$ over final spins and colors.
Take its real part for the interference.

## Linked SPINAS example

Set `build` to the HEPCAT build directory and `SPINAS_ROOT` to the
SPINAS source directory. The first two commands produce one formula
and the full client, respectively.

~~~sh
"$build/hepcat-loop-formulas" models sm neutralpair.ne.t.-+-+.loop mathematica
out=tests/results/neutral-pair
"$build/hepcat-sm-loop" models neutral-pair --spinas "$out"
cmake -S "$out" -B "$out/build" -DHEPCAT_BUILD="$build" -DSPINAS_ROOT="$SPINAS_ROOT"
cmake --build "$out/build" --parallel 1
"$out/build/pair-run" models ne t 500 .4
"$out/build/pair-run" models ne nm 800 -.27
ctest --test-dir "$build" -R '^sm_neutral_pair' --output-on-failure
~~~

The output includes `helicities.tsv` and 99 Born and 99 virtual
expressions in each of LaTeX and Mathematica. The generated
`neutral_pair_project::process` accepts `set_momenta` with four
future-directed momenta or `set_kinematics(s,z)`. `amp(h)` returns a
signed result in the stated center-of-mass convention. `amp2()` gives
the Born square. `result()` provides the full event.

## Tests

The C++ checks replay every physical helicity, verify the UV
cancellation, test the infrared pole and repeat the calculation at twice
the original scale. The [signed Feynman reference](../../tests/checks/neutral-pair-reference/)
provides 396 signed Born and virtual rows at
$(\sqrt{s}/\mathrm{GeV},z)=(500,0.4),(800,-0.27)$ and $\mu=M_Z,2M_Z$.
The two calculations share COLLIER for tensor integrals. The reference
supplies its own algebra, contractions and counterterms.

The [MadLoop comparison](../../tests/checks/neutral-pair-madloop/)
uses generated bare and rational terms with an independent real
on-shell subtraction. It retains the raw projections and the
subtractions separately, including the external absorptive phase
conversion for a top pair. Two projections give the real and
imaginary parts of $2 B^* V$. Compare 396 fixed-spin rows and
108 physical spin sums with the same masses, widths and scales.
The generated SPINAS project runs both external comparisons through
`set_momenta`. The comparisons test the two-body region at these
points. They do not establish an identity at arbitrary kinematics.

## Identical neutrino flavors

For $\nu_i\bar\nu_i\to\nu_i\bar\nu_i$ the elementary ends allow both
fermion pairings. HEPCAT orders the loop products by the fermion end
connected to the first external leg. To construct the annihilation
term it keeps that leg connected to the second one. This leaves three
proper four-end cycles. Three more cycles belong to the exchanged
pairing. An ordinary `sew_neutral_pair` call rejects such a channel so
that it cannot accidentally return just the first contribution.

There is only one physical chiral spin assignment. Its spinor factor
is proportional to $\langle14\rangle[23]$ in the all-incoming
labeling. Interchanging the two antifermion ends changes the sign of
the square bracket and contributes another minus sign from fermion
exchange. Write $D(s,z)$ for the direct projection in the stated
phase convention. The direct and exchange terms then add coherently,
$$
 t=\tfrac{s}{2}(z-1), \qquad
 \mathcal M(s,z)=D(s,z)+D(t,1+2s/t).
$$
The common spinor factor has the same numerical value, since
$t[1+(1+2s/t)]=s(1+z)$. At tree level this gives
$$
 B=-\frac{e^2\,s(1+z)}{4s_W^2c_W^2}
       \left(\frac{1}{s-M_Z^2}+\frac{1}{t-M_Z^2}\right).
$$
At one loop the substitution also acts on the arguments of all
two-, three- and four-end moments. In particular, a crossed product
can have an absorptive part even when the exchanged momentum is
spacelike. The transformation preserves the continuation of the
moments and never complex conjugates a physical answer.

~~~cpp
const auto y = sew_exchange_pair(sm, "ne", "ne", {-1,1,-1,1});
const exchange_pair identical(sm, "ne", "ne", in);
const auto fixed = identical.evaluate(500.L*500, .4L).helicity({-1,1,-1,1});
~~~

Use `direct_born` and `exchange_born` to inspect the two tree terms.
`direct` and `exchange` are the two loop contributions. The coherent
sums are `born` and `loop`. The numerical client stores the symbolic
expressions and reuses them at new physical points. Keep the model
alive for the lifetime of the client.

~~~sh
"$build/hepcat-loop-formulas" models sm exchangepair.ne.ne.-+-+.loop latex
out=tests/results/exchange-pair
"$build/hepcat-sm-loop" models exchange-pair --spinas "$out"
cmake -S "$out" -B "$out/build" -DHEPCAT_BUILD="$build" -DSPINAS_ROOT="$SPINAS_ROOT"
cmake --build "$out/build" --parallel 1
"$out/build/pair-run" models nl nl 500 .4
ctest --test-dir "$build" -R '^sm_pair_exchange' --output-on-failure
~~~

Each of the three species has one physical spin projection.
The [signed Feynman](../../tests/checks/exchange-pair-reference/neutrino.csv)
and [MadLoop](../../tests/checks/exchange-pair-madloop/neutrino-helicity.csv)
checks cover both angles and scales listed above. The spin sum in
this case consists of just one term.
