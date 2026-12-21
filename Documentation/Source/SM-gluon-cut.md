# The gluon two-point function between conserved color currents

For a single color exchange with Born amplitude \(\mathcal M_0\), HEPCAT
returns the dimensionless inverse coefficient \(\widehat\Pi(s)\) defined by
\[
 \delta\mathcal M=-\widehat\Pi(s)\mathcal M_0,\qquad s=q^2\ne 0 .
\]
The color delta is understood. We specify the pinch technique projection of
the physical two-gluon cut and use modified minimal subtraction. These
choices matter. A discontinuity by itself leaves a local subtraction
undetermined. An on-shell massless two-point integral is scaleless and
cannot determine a gluon field residue. When combining this result with
vertex and box contributions, remove the pieces already assigned to the
two currents by the Ward identities below.

## Sewing the physical states

Use the spinor contraction \(U\cdot V=\operatorname{tr}(U\operatorname{adj}V)/2\).
Write \(X,Y\) for the two conserved spinor currents, with complex conjugation
on the second side included in \(Y\). Put \(q=k_1+k_2\), \(r=k_1-k_2\).
Then \(q\cdot X=q\cdot Y=q\cdot r=0\) and \(r^2=-s\). Denote the two
gluon polarization dyads by \(A,B\). In the antisymmetric color product
of the two tree amplitudes we can use
\[
 F_X(A,B)=(X\cdot r)(A\cdot B)
       +2(q\cdot A)(X\cdot B)-2(q\cdot B)(X\cdot A).
\]
We have stripped the color, coupling and common \(1/s\). Terms proportional
to \(k_1\cdot A\) or \(k_2\cdot B\) drop out. **Apply the polarization sums
to the complete tree.** For instance, the two end emissions on a test
quark line give \([R(A,B,k_1)-R(B,A,k_2)]/2\) with
\[
 R(A,B,k)=s\,
 \frac{y^\dagger\operatorname{adj}(B)(p-k)\operatorname{adj}(A)x}
      {(p-k)^2},\qquad
 X\cdot A=y^\dagger\operatorname{adj}(A)x .
\]
Here \(\operatorname{adj}(p)x=0\) and
\(y^\dagger\operatorname{adj}(q-p)=0\). Null test spinors suffice to
verify the contraction. All numerical quark loops use the model masses.

Replacing \(A\) by \(k_1\) collapses the first chain by
\((p-k_1)\operatorname{adj}(p-k_1)=(p-k_1)^2\mathbf 1\).
The difference of the two orders gives \(-s X\cdot B\), cancelling the
corresponding term in \(F_X\). The other contraction works the same way.
For the complete tree \(T_X\) we obtain
\[
 T_X(k_1,B)=-(X\cdot r)(k_2\cdot B),\qquad
 T_X(A,k_2)=-(X\cdot r)(k_1\cdot A).
\]
Choose each gluon as the reference of the other. The physical spin sum
between dyads \(U,V\) is
\[
 -U\cdot V+
 \frac{2}{s}\big[(U\cdot k_1)(V\cdot k_2)
                 +(U\cdot k_2)(V\cdot k_1)\big].
\]
Applying this twice leaves the product of two metric contractions and
the Ward remainder \(-2(X\cdot r)(Y\cdot r)\). The pinch technique
assigns this remainder and the doubly contracted \(F_X F_Y\) to the
two-point function. The cross terms and remaining emission products are
separate. See [Papavassiliou and Pilaftsis, Sec. 4](https://arxiv.org/pdf/hep-ph/9605385#page=17).

In \(D=4-2\epsilon\) the internal contraction of \(F_X F_Y\) gives
\(D(X\cdot r)(Y\cdot r)+8s(X\cdot Y)\). The external spinors still
have two components. Including the Ward remainder and averaging over the
cut direction gives
\[
 \left\langle (X\cdot r)(Y\cdot r)\right\rangle
       =-\frac{s}{D-1}X\cdot Y,\qquad
 \widehat\Pi_G(s)=
 \frac{\alpha_s C_A}{4\pi}
 \left[-4+\frac{D-2}{2(D-1)}\right]B_0(s,0,0).
\]
The inverse coefficient includes the factor \(1/2\) for identical
gluons. The one-link massless contact integrates to zero in dimensional
regularization.

## Integration and local term

Use \(\Delta_{\rm UV}=1/\epsilon-\gamma_E+\log(4\pi)\) and
\[
 B_n(s,a,b)=\int_0^1 dx\,x^n
 \left[\Delta_{\rm UV}+\log
 \frac{\mu^2}{(1-x)a+xb-x(1-x)s-i0}\right].
\]
For \(L=\log[\mu^2/(-s-i0)]\), \(B_0(s,0,0)=\Delta_{\rm UV}+L+2\).
The angular coefficient starts at \(-11/3-\epsilon/9\). Its term linear
in \(\epsilon\) contributes when multiplied by the UV pole. Thus
\[
 \widehat\Pi_G(s)=-\frac{\alpha_s C_A}{4\pi}
  \left[\frac{11}{3}(\Delta_{\rm UV}+L)+\frac{67}{9}\right],\qquad
 \widehat\Pi_q(s)=\frac{8T_R\alpha_s}{4\pi}
  \sum_f (B_1-B_2)(s,m_f^2,m_f^2).
\]
Here \(C_A=3\), \(T_R=1/2\). At the exact threshold \(s=4m_f^2\),
the logarithm involves \((1-2x)^2\). The finite parts of \(B_1,B_2\)
are \(1+\tfrac12\log(\mu^2/m_f^2)\) and
\(\tfrac59+\tfrac13\log(\mu^2/m_f^2)\). These values require no
derivative at the branch point. The six-flavor coefficient of
\(\Delta_{\rm UV}\) is \(-7\alpha_s/(4\pi)\). We subtract only this
pole, with no finite decoupling or running of the input coupling.

The numerical path obtains the gluon term separately from the
[helicity splitting products](SM-gluon-loop.md). With the two soft
endpoints removed and the identical-state factor included, their
pure gluon moment is
\[
 M(\epsilon)= C_A\int_0^1 [x(1-x)]^{-\epsilon}[-2+x(1-x)]\,dx .
\]
Dividing by the massless scalar measure gives the same angular weight,
\[
 \frac{2 M(\epsilon)}{\mathrm B(1-\epsilon,1-\epsilon)}
  = C_A\left[-4+\frac{D-2}{2(D-1)}\right].
\]
Consequently the numerical coefficient is
\(\alpha_s[M(0)(\Delta_{\rm UV}+L)+M'(0)]/(2\pi)\).
The timelike logarithm has imaginary part \(+\pi\).

## C++ usage

```cpp
#include "model.hpp"
#include "sm_gluon_cut.hpp"
#include <iostream>

using namespace hepcat::sm_loop;
hepcat::model sm("models", 1, "SM", 4);
const auto f = sew_gluon_two(sm);
std::cout << f.total.latex() << '\n' << f.gauge.mathematica() << '\n';
const auto value = gluon_two(sm, -250000.L);
const auto replay = evaluate_gluon_two(f.total, sm, -250000.L,
                                       model_ew_inputs(sm).mz, model_alpha_s(sm));
std::cout << value.total.finite << ' ' << replay.finite << '\n';
```

The elementary model must contain the supported three-gluon spinor seeds,
massless adjoint contact and massive fundamental quark currents. The
planner identifies all flavors. The default scale is the model \(M_Z\)
and the coupling is the model parameter GG squared over \(4\pi\).
The overload taking \(s,\mu,\alpha_s\) accepts independent numerical
inputs. In each of `gauge`, `quarks` and `total`, `uv` multiplies
\(\Delta_{\rm UV}\), `finite` is the remaining complex coefficient and
`tree` and `ir` vanish for this insertion.

## Independent checks

The pinch technique coefficient equals the one-loop background-field
coefficient at quantum gauge parameter one. The conventional Feynman-gauge
gluon plus ghost insertion differs by
\(\Pi_{\rm ord}-\widehat\Pi_G=2 C_A\alpha_s B_0(s,0,0)/(4\pi)\).
See [Watson, Eqs. (1.7), (1.10) and (1.11)](https://arxiv.org/pdf/hep-ph/9606381#page=5)
with the opposite sign for the exchange coefficient.

CTest `sm_gluon_cut` checks the Ward contractions at five angles, the
symbolic and numerical results and a separate ordinary gluon and ghost
integral at twelve virtualities including every massive threshold. It
then compares sixteen signed [MadLoop gluon insertions](../../tests/checks/gluon-cut-madloop/README.md)
and their sums with the [massive quark insertions](../../tests/checks/gluon-quark-vacuum-madloop/README.md).
The background export records the dimensional spin trace correction in
its own column. The largest difference in the signed interference divided
by the Born square was below \(5.4\times10^{-14}\). These are timelike
and spacelike current insertions in quark scattering. They do not test
a standalone two-particle scattering rate.
