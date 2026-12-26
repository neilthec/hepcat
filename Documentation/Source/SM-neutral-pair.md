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
exchange. The code swaps the two rows before contracting the spin
indices. This keeps the external spinors and their phases fixed.
Writing $t=s(z-1)/2$, the two pairings at tree level give
$$
 B=-\frac{e^2\,s(1+z)}{4s_W^2c_W^2}
       \left(\frac{1}{s-M_Z^2}+\frac{1}{t-M_Z^2}\right).
$$
There is no need to divide by $t$ to construct a crossed scattering
angle. At one loop the exchanged momentum enters the two-, three-
and four-end moments directly. A crossed product can still have an
absorptive part when the exchanged momentum is spacelike.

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

## Charged partners and the longitudinal projection

For $\nu_i\bar\nu_i\to\ell_i\bar\ell_i$ the direct current still
contains the neutral interactions, with the correct charged mass.
The second pairing couples a neutrino to its charged partner at each
end. Use the same `sew_exchange_pair` function with `ne,e`, `nm,m`
or `nl,l`. The `exchange-pair` project covers these three choices in
addition to the three identical neutrino pairs.

Let $K=p_1-p_3$, $t=\det K$ and $w=M_W^2$. In two-component notation
the spin matrices on the two ends act on the columns on legs 1 and 4.
Exchange the rows on legs 2 and 3 to obtain the charged pairing.
Denote the resulting left-handed sandwiches by $J(X)$ and $L(X)$.
For the matrix units $E_{ij}$ the dual contraction reads
$$
 C=2\big[J(E_{11})L(E_{22})+J(E_{22})L(E_{11})
         -J(E_{12})L(E_{21})-J(E_{21})L(E_{12})\big].
$$
Write $U=J(K)$, $V=L(K)$ and let $g$ be the charged coupling
read from the model. Including the fermion exchange sign, the
charged Born term is
$$
 -\frac{g^2}{t-w}\left(C-\frac{UV}{w}\right)
 \equiv B_W.
$$
The two projections of the internal two-point function can differ.
Write $\Pi_\parallel(t)=\Pi_T(t)-tH(t)$. HEPCAT takes $H$ directly
from the coefficient of the two momentum insertions. For example,
a closed fermion pair contributes its coupling and color factor times
$B_1-B_2$, the moment with weight $u(1-u)$. Thus the calculation
requires no division by $t$.

Holding the external spinors and the coupling fixed gives
$$
 \partial_w B_W=\frac{B_W-g^2UV/w^2}{t-w}.
$$
The two-point contribution with its mass and coupling variations is
$$
 2\frac{\delta g}{g} B_W-
 (\Pi_T-\delta w)\,\partial_w B_W-\frac{g^2UV}{w^2}H.
$$
The field variation of the internal line cancels against those of
its two ends. The two external pairs supply their left-handed residue
shifts. For a corrected end with incoming fermion momentum $p$ and
outgoing momentum $q$, keep the two momentum coefficients multiplying
$p$ and $p-q$ separately. Contracting $p-q=K$ with the massive link
gives $(1-t/w)/(t-w)=-1/w$. The sign reverses on the other end.
All internal masses come from the model and the transfer stays
independent of $M_W^2$.

Finally the planner generates six proper cycles for this second
ordering. Contract the spin indices before integrating and remove
the matching denominator whenever a momentum contraction produces
an inverse link. With a photon link only the dual contraction
contributes. These products, the two corrected charged ends and
the charged two-point terms give `exchange`. Add `direct` before
forming the interference. In particular the infrared pole must be
the massive soft factor above times the **coherent** Born amplitude.

~~~cpp
const auto a = sew_exchange_pair(sm, "ne", "e", {-1,1,-1,1});
const exchange_pair charged(sm, "ne", "e", in);
const auto event = charged.evaluate(500.L*500, .4L);
~~~

~~~sh
"$build/hepcat-loop-formulas" models sm exchangepair.ne.e.-+-+.exchange latex
"$out/build/pair-run" models ne e 500 .4
~~~

At this point the $(-,+,-,+)$ electron amplitude gives
$B=1.05107533284$ and $V_{\rm finite}=0.426876426231+0.029309532962\,i$
at $\mu=M_Z$. The three charged flavors add 12 physical spin
assignments and therefore 48 [signed checks](../../tests/checks/exchange-pair-reference/charged.csv),
48 [MadLoop spin projections](../../tests/checks/exchange-pair-madloop/charged-helicity.csv)
and 12 spin sums on the stated grid. For these charged final states
the virtual result still needs real emission for an infrared-safe
cross section.

## Charged lepton beams and a final neutrino pair

Use the `exchange-pair` project for $\ell^-\ell^+\to\nu_j\bar\nu_j$.
For $j=\ell$ include both the neutral current and the charged exchange
with its fermion sign. For the other two flavors the charged exchange
vanishes. The standard model used here has real couplings and
diagonal mixing.

For fixed $s$ and scattering cosine, reverse both open lines in the
signed amplitude. The transformation that interchanges the two axes
in the scattering plane acts on the two-component helicity basis by

$$
\begin{pmatrix}
 \cos(\theta/2)&\sin(\theta/2)\\
 \sin(\theta/2)&-\cos(\theta/2)
\end{pmatrix}.
$$

It maps the spinor $(1,0)$ onto
$(\cos(\theta/2),\sin(\theta/2))$ and the spinor $(0,1)$ onto
the negative of $(-\sin(\theta/2),\cos(\theta/2))$. The four signs
give the product of the four doubled helicities. Thus

$$
\mathcal M(\ell^-_{h_1}\ell^+_{h_2}\to\nu_{j,h_3}\bar\nu_{j,h_4})
= h_1h_2h_3h_4\,
\mathcal M(\nu_{j,h_3}\bar\nu_{j,h_4}\to\ell^-_{h_1}\ell^+_{h_2}).
$$

Each scalar integral retains its causal prescription and absorptive
part. The ordered masses become $(m_\ell,m_\ell,0,0)$. The beam
average now divides the spin sum by four. The flux uses the incoming
charged masses. Generate real photon emission with the charged leptons
in the initial state, including radiation from the exchanged charged
line when present.

~~~sh
"$build/hepcat-loop" models e E Ne ne --require-crossing --spinas tests/results/ee-nunu
"$build/hepcat-loop-formulas" models sm exchangepair.e.nm.-+-+.loop mathematica
~~~

[Independent checks](../../tests/SM-1-loop-inventory/scattering/neutrino-final.md)
use charged beams directly in the signed reference, MadLoop and MadFKS.

## Elastic scattering of a neutrino on a charged fermion

Choose the beams in the first two slots. Cross the final particles to
the all-incoming convention. For example, to scatter a muon on an
electron neutrino, use the ordinary particle-list constructor.

~~~sh
b=tests/results/sm-ir
out=tests/results/ne-muon
"$b/hepcat-loop" models ne m Ne M --require-crossing --list --spinas "$out"
python3 "$out/run_spinas.py" --models models --build "$b" --spinas "$SP"
python3 "$out/run_hosts.py" --models models --build "$b" --spinas "$SP" \
  --calchep "$CH" --madgraph "$MG" --roots 500 --cut .8 --radiation-fraction .04
~~~

The exported order is neutrino first. The polar angle is that of
the scattered neutrino. With partner mass $m$ the momentum magnitude
is $(s-m^2)/(2\sqrt{s})$. The two-body transfer is spacelike,
$t=-(s-m^2)^2(1-\cos\theta)/(2s)$. The other two-body invariant is
$u=2m^2-s-t$. HEPCAT contracts the physical spinors in this frame
before attaching the loop integrals. Specifying antiparticle names
reverses the corresponding current. Keep the quark masses from model 1.

For one spin assignment use

~~~cpp
auto x = hepcat::sm_loop::sew_neutral_transfer(sm, "ne", "m", {-1,-1,-1,-1});
auto tex = x.loop.latex_compact();
auto wl = x.loop.mathematica();
~~~

The four doubled helicities follow the physical order. The field
`loop` contains the complete electroweak correction. For a quark the
separate `gluon` field gives the QCD correction. The host sums the
two interferences and includes the real emission with the same energy
cut. There is one allowed neutrino helicity and an average over the
two incident charged spins. A final color sum cancels the incident
color average.

The [point checks](../../tests/SM-1-loop-inventory/scattering/nu-transfer/README.md)
and [native integration](../../tests/SM-1-loop-inventory/scattering/nu-fks/README.md)
use independent references. The reference grids are unnecessary for
building or running either host.

For a charged lepton in the same doublet, for example
`ne E Ne e`, the constructor also exchanges the outgoing spinors
and includes the charged interaction with the relative fermion sign.
For a neutrino and a positron this second term carries the invariant
$s$. For a neutrino and an electron it carries $u$. The host squares
the coherent sum. The `weak` field in this case includes all the
attachments to the charged exchange, including those with photons.
Use `loop` for the full electroweak correction in either case.

## Two massive fermions

Use the same interface when the first fermion is a charged lepton
and the second is another lepton species or a quark. For example,
to scatter a positron on a positive tau, request the two physical
beams followed by the conjugates of the scattered particles.

~~~sh
out=tests/results/positron-tau
"$b/hepcat-loop" models E L e l --require-crossing --list --spinas "$out"
python3 "$out/run_hosts.py" --models models --build "$b" --spinas "$SP" \
  --calchep "$CH" --madgraph "$MG" --roots 500 --cut .8 --radiation-fraction .04
~~~

With incident masses $n,m$ the center-of-mass momentum satisfies
$4s k^2=[s-(n+m)^2][s-(n-m)^2]$. The exchanged invariant is
$t=-2k^2(1-\cos\theta)$ and the other invariant is
$u=(n^2-m^2)^2/s-2k^2(1+\cos\theta)$. The constructor uses both
masses in the external spinors. Photons can now attach to either line
or join the two lines. For a quark, real and virtual gluons also
contribute. Use the same cuts for both orders.

For the analytic expression call
`sew_neutral_transfer(sm,"E","L",{-1,-1,-1,-1})`. The numerical
`amplitudes` array contains 16 entries in lexicographic order from
`----` to `++++`, with the last spin changing fastest. The
unpolarized rate averages over all four incoming spin assignments.
The [independent MadFKS check](../../tests/SM-1-loop-inventory/scattering/charged-fks/README.md)
has separate matrix elements and integration. For charged lepton
scattering on quarks, the native validation driver uses a larger
integration grid for the separate QCD correction. Its default grid and
production counts are 8,192 and 262,144 per iteration for QCD and 2,048
and 32,768 for the electroweak contribution. The exported host settings
and the event selection are unchanged.

For two identical charged leptons give the same beam name twice,
for instance `e e E E` in the particle-list constructor. We exchange
both outgoing wave functions, keeping their phases in the same frame,
and subtract the second pairing before forming the interference.
The exported rate divides the final phase space by $2!$ once.
Opposite charges of the same flavor also admit annihilation. Use
the [elastic pair](SM-elastic-pair.md) for that case.
