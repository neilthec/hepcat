# Photonic vertex correction for a massive fermion pair

A photon sewn between the two ends of a neutral current gives the same
five form factors for an incident or an outgoing fermion pair. Use the
mass of the fermion on that line. For \(e^-e^+\to t\bar t\), for example,
evaluate the incoming coefficients with \(m_e\) and the outgoing
coefficients with \(m_t\).

```cpp
#include "model.hpp"
#include "sm_pair_vertex.hpp"

void example() {
    using namespace hepcat::sm_loop;
    hepcat::model sm("models",1,"SM",4);
    const auto in = model_ew_inputs(sm);

    const auto symbolic = sew_pair_vertex();
    const auto text = symbolic.pseudoscalar.finite.latex();
    const auto pole = symbolic.vector.single_pole.mathematica();

    const long double s = 500.L*500.L;
    const auto beam = evaluate_pair_vertex(in.masses[6],s,in.scale);
    const auto pair = evaluate_pair_vertex(in.masses[0],s,in.scale);
}
```

Link with `hepcat_sm_loop`. Use GeV for the mass and dimensional scale
and \({\rm GeV}^2\) for \(s\). The physical threshold \(s=4m^2\) is
singular. The coefficients are complex for timelike production. Each of
`vector`, `axial`, `momentum`, `scalar` and `pseudoscalar` contains
`uv`, `double_pole`, `single_pole` and `finite`. They are corrections
to the respective tree structures, with the tree coupling and
\(e_f^2/(16\pi^2)\) removed. Here \(e_f\) is the charge including the
electric coupling.

For the [two-pair amplitude and rate](SM-pair-virtual.md) the same
coefficients are used once at each mass. We check the vector form
factors against the one-loop terms of [Bernreuther et al.](https://arxiv.org/pdf/hep-ph/0406046#page=27),
Eqs. (50) to (52) and (68) to (69), with the color factor set to one
and the common normalization removed.

## How to contract the result

Order the spinors along the fermion line with left momentum \(q\) and
right momentum \(p\), and use \(s=(q-p)^2\). The final pair has
\(q=p_t,\ p=-p_{\bar t}\) and the initial pair has
\(q=-p_{e^+},\ p=p_{e^-}\). Write \(X_0=X,\ X_1=\bar X\), with the
bar denoting the two-component adjugate. For a transverse insertion
\(X\), \((p,X)=(q,X)\), where
\((p,X)=\operatorname{tr}(p\bar X)/2\). Let \(L_i,R_i\) be the
two-component rows and columns at the ends, with the crossing signs
included. With the five form factors denoted by \(V,A,T,S,P\), the
transverse correction is

\[
 \frac{g_L+g_R}{2}\sum_{i=0,1}
   \big[V L_i X_i R_i + T (p,X) L_i R_{1-i}\big]
 +\frac{g_L-g_R}{2}\,A\sum_{i=0,1}(-1)^i L_i X_i R_i .
\]

The Higgs insertion has \(S\sum_i L_i R_{1-i}\) times its tree coupling.
For the longitudinal part of a massive neutral exchange use the axial
divergence. The on-shell spinor equations give

\[
 \sum_i(-1)^i L_i(q-p)_iR_i
   =-2m\sum_i(-1)^i L_i R_{1-i}.
\]

The corrected right hand side carries \(P\). Using the transverse \(A\)
here would miss the longitudinal term. The sign of the divergence
reverses if the momentum transfer is taken as \(p-q\). The relative
factor \(P\) stays the same.

For the full pair amplitude the two terms combine before the transfer
can enter a denominator. With \(s=\det(p-q)\), integration by parts
gives
\[
 P-A=s\int_0^1\frac{3/2-2u(1-u)}{m^2-(s+i0)u(1-u)}\,du .
\]
The two projections have the same soft pole. The remaining angular
integral is \(3J_0/2-2B_0'(s,m^2,m^2)\). The symbolic pair output
uses these two moments directly, also for a spacelike transfer.

## Reduction and angular integrals

The [open-line reduction](SM-open-line.md) repeatedly uses
\(X\bar Y+Y\bar X=2(X,Y)\mathbf1\) until each external momentum acts
on its own spinor. The sum and difference of the two chiral scalar
insertions differ in one operation. Moving \(p\) past the chiral
difference changes the sign of its external mass term. The resulting
pseudoscalar projection uses exactly the scalar angular integrals.
The on-shell mass shift is included for both scalar insertions. Keep
the angular trace in \(4-2\epsilon\) dimensions through multiplication
by the ultraviolet pole.

In the symbolic output `LoopM` is \(m\) and `LoopS` is \(s\).
For \(b=m^2-(s+i0)u(1-u)\), define

\[
 J_0=\int_0^1\frac{du}{b},\qquad
 J_{\log}=\int_0^1\frac{\log(\mu^2/b)}{b}\,du,\qquad
 L=\log\frac{\mu^2}{m^2}.
\]

These are `LoopJ0`, `LoopJLog` and `LoopMassLog`.
The remaining moment `LoopLog` follows by integrating the derivative
of \((u-\tfrac12)\log(\mu^2/b)\),

\[
 \int_0^1\log(\mu^2/b)\,du=L+2+\frac{s-4m^2}{2}J_0 .
\]

For timelike production write \(w=2\operatorname{acosh}(\sqrt{s}/2m)-i\pi\).
The logarithmic moment involves \(\log\cosh(tw/2)\) for \(0\le t\le1\).
Near threshold, separate its rapidly varying part using
\[
 \cosh(tw/2)=\frac{\pi-itw}{2}\frac{\sinh u}{u},\qquad
 u=\frac{tw+i\pi}{2}.
\]
Integrating the first logarithm analytically leaves a smooth integrand
even when the pair velocity is small.

The renormalized ultraviolet and double-pole coefficients vanish.
The single pole of \(V,A,S,P\) is \((2m^2-s)J_0-2\). The momentum
coefficient has no pole. With
\(C=(2m^2-s)J_{\log}-2L\), the finite parts reduce to

\[
\begin{aligned}
 V &= C-4+\tfrac32(4m^2-s)J_0 ,&
 A &= V-4m^2J_0 ,&
 T &=-2mJ_0 ,\\
 P &= C-2 ,&
 S &= P-4m^2J_0 .
\end{aligned}
\]

The [vertex test](../../tests/checks/sm-pair-vertex.cpp) evaluates the
timelike moments independently by integrating the rapidity logarithm
with a dilogarithm. It also contracts the axial insertion with the
transfer to check \(P\), and checks \(V+mT=0\) and \(-mT=2\) at
zero transfer. The [open-line tests](../../tests/checks/sm-open-line.cpp)
compare the transverse and scalar projections with MadLoop reference
values. The vertex correction by itself omits photon exchange between
the two different lines and [real radiation](SM-pair-photon.md).
