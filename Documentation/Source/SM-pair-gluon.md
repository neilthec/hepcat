# Virtual gluon correction to lepton annihilation

We consider $\ell\bar\ell\to q\bar q$ with the six lepton species
$e,\mu,\tau,\nu_e,\nu_\mu,\nu_\tau$ and the six quarks of model 1.
Use ordered physical momenta, a diagonal mixing matrix and vanishing
widths. Let $s$ be the squared center-of-mass energy and $z$ the cosine
of the angle between the incident lepton and the outgoing quark in that
frame. Each helicity label is twice the physical helicity. We take the
lepton along the positive third axis and the quark in the scattering
plane with positive first component. The phase in this frame is common
to the tree and loop. For each external color, the amplitude carries one
Kronecker delta on the quark pair.

## Sewing and projection

The incident line carries no color. Both ends of the additional virtual
gluon therefore lie on the same open quark line. Sewing that line leaves
the neutral interaction between the two pairs unchanged. We retain the
photon, the transverse and longitudinal $Z$, and the Higgs, with all
masses and couplings from model 1. For an incident neutrino only the
left-handed neutral weak end contributes.

The external two-component spinors project the current onto five
structures in `virtual_spin::vertices().second`. The first two are the
vector and axial transverse terms and the third contains the independent
momentum insertion. The fourth is the scalar current on the Higgs and the
fifth is the pseudoscalar current from the axial divergence. The latter
two include the quark mass counterterm. The relative signs of the
currents follow the tree amplitude. The five coefficients in
`sew_pair_vertex()` are independent of the color of the exchanged massless
vector. The color contraction at its two ends gives $C_F=4/3$.
`sew_open_line` checks the two couplings and supplies the common factor
$C_F g_s^2/(16\pi^2)$. This procedure also retains the contributions of
order $m_\ell m_q$.

The UV and double poles vanish separately. For $\beta=\sqrt{1-4m_q^2/s}$
the remaining pole in the virtual amplitude is
$$
V_{\mathrm{IR}} =
 B\,\frac{C_F\alpha_s}{4\pi}
 \left[\frac{1+\beta^2}{\beta}
 \left(\log\frac{1+\beta}{1-\beta}-i\pi\right)-2\right].
$$
Here $B$ is the Born amplitude for the same ordered spins and colors.
The sign of the imaginary term is fixed by the timelike $s+i0$ cut.
The real part of this pole cancels the integrated soft real emission in
the corresponding interference. A cross section also requires the finite
real correction and a prescription for any event cuts. The virtual
client supplies no such cross section.

## Symbolic and numerical calls

Use the elementary model and link the C++ client to `hepcat_sm_loop`.

~~~cpp
#include "model.hpp"
#include "sm_gluon_cut.hpp"
#include "sm_pair_gluon.hpp"

using namespace hepcat::sm_loop;
const hepcat::model sm("models", 1, "SM", 4);
const auto in = model_ew_inputs(sm);
const auto alpha_s = model_alpha_s(sm);
const auto x = sew_pair_gluon(sm, "e", "t", {-1,1,-1,1});
const auto tex = x.loop.latex_compact();
const auto wl = x.loop.mathematica_compact();
const auto check = evaluate_pair_gluon_expression(x.loop, sm, in, alpha_s,
                                                 500.L*500, .4L);
const pair_gluon pair(sm, "e", "t", in, alpha_s);
const auto event = pair.evaluate(500.L*500, .4L);
const auto v = event.helicity({-1,1,-1,1});
~~~

The symbolic answer retains the pole in `LoopEpsilon` and the mass
and invariant arguments of the `LoopPair` moments. Use
`evaluate_pair_gluon_expression` to replay the expression at physical
$s$ and $-1<z<1$ with the specified strong coupling. `pair_gluon` binds
the model once and evaluates the five complex form factors once per event.
The direct convenience call is
`evaluate_pair_gluon(sm,"e","t",in,alpha_s,s,z)`.

`v.born` and `v.loop` refer to one matching color and one spin state.
`event.born` and `event.virt` give $|B|^2$ and the Laurent coefficients
of $2\operatorname{Re}(B^*V)$ with the color sum and initial spin
average. Each neutrino beam has one physical helicity. The twelve unused
slots of a padded sixteen-state grid are exactly zero in that case.
No average over fictitious neutrino spins is applied.

## SPINAS

`write_pair_gluon_spinas(sm,directory)` writes a linked client for all
36 choices of external flavors. It also writes `helicities.tsv` and
a Born and virtual formula in both Mathematica and LaTeX for each of the
360 physical spin assignments. With `SPINAS_ROOT` pointing to SPINAS
and `build` the HEPCAT CMake build directory, run

~~~sh
"$build/hepcat-loop-formulas" models sm gluonpair.e.b.-+-+.loop latex
out=tests/results/pair-gluon-spinas
"$build/hepcat-sm-loop" models pair-gluon --spinas "$out"
cmake -S "$out" -B "$out/build" -DHEPCAT_BUILD="$build" -DSPINAS_ROOT="$SPINAS_ROOT"
cmake --build "$out/build" --parallel 2
"$out/build/pair_gluon-run" models e t 500 .4
"$out/build/pair_gluon-run" models ne b 800 -.27
~~~

The generated `pair_gluon_project::process` accepts `set_momenta` for
four future-directed on-shell momenta and `set_kinematics(s,z)` in
the pair frame. Use `amp(h)` for a signed helicity in the stated
phase convention, `amp2()` for the averaged tree square and `result()`
for all virtual projections.

For charged beams the existing massive linked pair project also supplies
`photonic_and_closed::gluon()` and `pair-run --gluon models 500 .4`.
The electroweak results and the real photon integral remain separate.

## Independent checks

~~~sh
cmake --build "$build" --target test_sm_pair_gluon --parallel 1
probe="$build/test_sm_pair_gluon"
f=tests/checks/pair-gluon-reference
m=tests/checks/pair-gluon-madloop
"$probe" models
"$probe" models --reference "$f/reference.csv"
"$probe" models --reference-neutrino "$f/neutrino.csv"
"$probe" models --madloop "$m"
"$probe" models --madloop-neutrino "$m"
"$probe" models --shell "$m"
"$probe" models --native "$m"
"$probe" models --shell-neutrino "$m"
"$probe" models --native-neutrino "$m"
"$probe" models --legacy tests/checks/open-madloop/virtual.csv
~~~

The internal scan checks the symbolic projection against the direct
evaluation for every spin assignment, the two pole cancellations, the
complex soft pole, its integrated real counterpart and the dependences
on $\mu$ and $\alpha_s$. The independent signed Feynman comparison uses
one matching color. MadLoop checks the full complex $2B^*V$ for each
spin and the physical average at $\mu=M_Z,2M_Z$. Both use 500 and
800 GeV at $z=0.4,-0.27$, respectively. The 9 legacy rows test a
different set of masses including a massless electron.

The [MadLoop reference](../../tests/checks/pair-gluon-madloop/README.md)
describes the numerical precision controls. The charged-beam and [neutrino](../../tests/checks/pair-gluon-madloop/neutrino.md) diagnostic
runs retain the residuals for native inputs and for restored mass-shell
invariants alone. The matched run also preserves the working precision
in the logarithm of the mass ratio. No adjustment is inferred from
the HEPCAT answer.
