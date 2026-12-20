# The transverse three-jet current at one loop

For a time-like color singlet decaying to a massless quark, antiquark and
gluon, the poles alone do not determine the answer. The C++ routines in
`sm_three_jet.hpp` also evaluate the finite QCD correction. They use the
helicity results of [Bern, Dixon and Kosower, Appendix IV](https://arxiv.org/abs/hep-ph/9708239),
who credit Giele and Glover, Phys. Rev. D46 (1992) 1980, with the earlier
spinor-helicity calculation. This is a specialization of published amplitudes.
It does not derive arbitrary finite remainders from the infrared operator.

## Spinor expression

`symbolic_three_jet()` gives three HEPCAT expressions. They share the same
two-component spinor algebra with the numerical calculation. The quark,
antiquark and gluon have labels \(1^+,2^-,3^+\). The pair \(4^-,5^+\)
projects the transverse current. All five momenta sum to zero, with
\(Q^2=s_{45}=s_{12}+s_{13}+s_{23}\). In this decay region each of
\(s_{12},s_{13},s_{23}\) is strictly positive. The tree projection is

\[
 T=\frac{\langle24\rangle^2}
 {\langle13\rangle\langle23\rangle\langle45\rangle}.
\]

Strip the common phase, color, strong coupling and normalization of the
parent projection. Write \(g_R=v-a\), \(g_L=v+a\) for the external quark.
The tree is \(g_R T\). For this helicity the finite virtual amplitude is

\[
 \frac{\alpha_s}{4\pi}
 \left[g_R F_{\rm open}
 +\sum_{\rm doublets}(g_L^{u}-g_R^{u}) F_{\rm axial}(m_u,m_d)\right].
\]

Here \(u,d\) label the upper and lower members of each doublet with
opposite axial couplings. The terms in the brackets are built from
`finite_open` and `finite_axial`. The first includes both color orderings.
Exchanging legs 2 and 3 in (IV.1) puts both orderings in the same labels.
The two tree projections have opposite signs. After combining the cut
and scalar terms, the open contribution is \(N_c\) times the first
primitive plus \(1/N_c\) times the second, including the finite shift
\(-C_F T\) for the renormalized 't Hooft-Veltman convention. Each
logarithm of a time-like scale uses \(\log(\mu^2/s_{ij})+i\pi\).

The closed current contains the axial triangle. In (IV.11) the top
contribution is expanded in the inverse mass. We retain the full integral
from (II.14) through (II.16),

\[
 F_{\rm axial}=-\frac{[53][31]\langle24\rangle}{Q^4}
 \,2 Q^2\{f(m_d)-f(m_u)\},\qquad
 f(m)=\int_0^1du\int_0^{1-u}dw\,
 \frac{uw}{m^2-u w s_{12}-u(1-u-w)Q^2-i0}.
\]

The symbolic head `LoopAxialF[m,0,s12,s45]` denotes \(f(m)\).
For \(x=s_{12}/Q^2\) the massless answer is
\(2Q^2 f(0)=[1+\log(x)/(1-x)]/(1-x)\).
For \(r=Q^2/m^2\leq2\) we integrate the geometric series term by term,

\[
 2Q^2 f(m)=2\sum_{n=0}^\infty
 \frac{n!(n+1)!}{(2n+4)!}\,r^{n+1}
 \sum_{j=0}^n(j+1)x^j.
\]

At larger \(r\) we integrate over \(w\) and use the two logarithmic
moments with weights \(1\) and \(1/u\). This keeps the heavy-pair cut.
A degenerate doublet cancels before evaluation.

```cpp
using namespace hepcat::sm_loop;
auto f = symbolic_three_jet();
std::cout << f.tree.latex() << '\n'
          << f.finite_open.mathematica() << '\n'
          << f.finite_axial.latex() << '\n';
```

For the same three complex projections call
`three_jet_amplitude(legs,mu,mUp,mDown)` with five pairs of angle and
square spinors in the HEPCAT convention. The numerical spinors must
satisfy momentum conservation. The label sequence and signs above are
fixed. The method assumes interior kinematics and does not provide
crossed scattering regions or a subtraction prescription.

## Polarization sum and validation

Choose a real plane for the three final momenta in the parent's rest
frame. The normalized spinors of the auxiliary pair can be taken
proportional to \((r,s)\) and \((-s,r)\), with \(r^2+s^2=1\). A
transverse current is a symmetric rank-two spinor, so each projection
has the form \(A r^2+B s^2+C r s\). The values at \((1,0)\), \((0,1)\)
and \((1,1)/\sqrt2\) recover \(A,B,C\). Contracting two projections gives
\(A^*A'+B^*B'+C^*C'/2\). Charge conjugation and parity give the
remaining massless helicities. The axial term then interferes with the
axial part of the external current.

For the following example `sm` is elementary model 1. We take five
active massless flavors, decouple the top in the strong coupling, and
keep its mass in the axial triangle. Equal-mass light doublets cancel.

```cpp
#include "sm_open_line.hpp"
#include "sm_three_jet.hpp"

using namespace hepcat::sm_loop;
ew_inputs in;
const auto q2 = in.mz*in.mz;
const auto g = evaluate_open_line(
    sew_open_line(sm,"u","Z",fermion_sector::qcd,true),sm,q2,in);
three_jet_current z{g.primary_coupling,g.axial_coupling,
                    {{in.masses[0],0,g.axial_coupling}}};
const auto r = three_jet_decay(z,.2L*q2,.3L*q2,.5L*q2,in.mz,.118L);
std::cout << r.born << ' ' << r.finite << '\n';
```

This gives a spin-averaged Born weight of \(3.1196580450\) and a finite
coefficient of \(13.6255785216\). Each Laurent coefficient multiplies
the Born weight times \(\alpha_s/(2\pi)\) in the signed interference
\(2\operatorname{Re}\overline{\mathcal M_0^*\mathcal M_1}\), stripping
\((4\pi)^\epsilon/\Gamma(1-\epsilon)\).
`axial_interference` is already included in `finite`.
The two poles come from the massless color operator with
\((T_{12},T_{13},T_{23})=(1/(2N_c),-N_c/2,-N_c/2)\).

`tests/checks/sm-three-jet.cpp` checks the complex scale dependence,
spinor phases, doublet cancellation and the onset of the heavy cut.
It compares the Born weight and all three Laurent coefficients against
`tests/checks/open-madloop/gluon.csv` for three momentum configurations
and three scales each. The largest absolute differences in the normalized
and raw finite coefficients were below \(1.1\,10^{-13}\) and
\(1.1\,10^{-14}\), respectively. These MadLoop entries test the signed
interference. They do not test the entire complex helicity amplitude.
