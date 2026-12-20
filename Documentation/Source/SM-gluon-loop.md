# A gluon cut and the one-loop poles of massless QCD amplitudes

The C++ routines in `sm_gluon_loop.hpp` sew the two physical gluon helicities and the two quark helicities in the collinear limit. They give a spin-correlated cut, the running of the strong coupling and the infrared poles of an arbitrary massless colored amplitude. These data leave the finite hard amplitude and the external gluon field convention undetermined.

## The transverse cut

```cpp
#include "model.hpp"
#include "sm_gluon_loop.hpp"
#include <iostream>

using namespace hepcat::sm_loop;
hepcat::model sm("models", 1, "SM", 4);
const auto cut = symbolic_gluon_cut(sm);
std::cout << cut.gg_flip.latex() << '\n'
          << cut.relative_coupling_uv.mathematica(false) << '\n';
```

The symbolic entry point checks the two three-gluon brackets and their common coupling against both quark helicity interactions of the elementary model. For collinear daughters 1 and 2 set \(t=1-z\), \(w=zt\), \(|1\rangle\simeq\sqrt z\,|P\rangle\), \(|2\rangle\simeq\sqrt t\,|P\rangle\) and similarly for square spinors. For example, on the complex three-point branch, the bracket ratios of the angle seed obey
\[
 \frac{\langle12\rangle^3}{\langle2P\rangle\langle P1\rangle}
 \ \propto\ \frac{\langle12\rangle}{\sqrt{zt}},
 \qquad
 \frac{\langle2P\rangle^3}{\langle P1\rangle\langle12\rangle}
 \ \propto\ \frac{z^2\langle12\rangle}{\sqrt{zt}} .
\]
Exchanging 1 and 2 gives the \(t^2\) weight. The conjugate seed gives the other parent helicity. This is the spinor splitting construction reviewed by [Dixon](https://arxiv.org/abs/1310.5353). The fermion bracket has one power of the momentum fraction.

Remove the common scalar pole and coupling. Let \(u=e^{i\phi}\) be the unit phase of the relative transverse bracket, with a fixed choice of parent helicity phases. Up to daughter phases the two rows of coefficients for each cut are
\[
 S_{gg}=\sqrt{C_A/w}
 \begin{pmatrix}1&z^2u&t^2u&0\\0&t^2u^*&z^2u^*&1\end{pmatrix},
 \qquad
 S_{q\bar q}=\sqrt{T_R}
 \begin{pmatrix}zu&-tu\\-tu^*&zu^*\end{pmatrix}.
\]
`transverse_gluon_cut(z,u,nc)` returns \(S S^\dagger\) as the common diagonal and the \(+,-\) element. The other off-diagonal entry is its complex conjugate. With \(\rho=u^2\),
\[
 P_{gg}^{++}=C_A(1+z^4+t^4)/w,\qquad
 P_{gg}^{+-}=2C_Aw\rho,\qquad
 P_{q\bar q}^{++}=T_R(1-2w),\qquad
 P_{q\bar q}^{+-}=-2T_Rw\rho.
\]
The two interference terms average to zero over the azimuth. Keep them when contracting a polarized Born amplitude. If the helicity basis is rephased, rotate the interference on both sides of the cut consistently.

## Running coupling

Use \(C_A=N_c\), \(T_R=1/2\) and \(n_f\) active massless fundamental flavors. The resolved spinors have two components. Continue the unresolved polarization average and integration measure to \(4-2\epsilon\) dimensions as in [Catani and Seymour, Eqs. (4.13) to (4.18)](https://arxiv.org/pdf/hep-ph/9605323#page=21). The averaged quark term becomes \(T_R[1-2w/(1-\epsilon)]\). The gluon average is unchanged. Dividing the gluon pair by two and removing the two soft endpoints \(C_A(1/z+1/t)\) gives
\[
 M(\epsilon)=\int_0^1 dz\, w^{-\epsilon}
 \left\{C_A(-2+w)+n_f T_R\left[1-\frac{2w}{1-\epsilon}\right]\right\}.
\]
The two integrals are \(B(1-\epsilon,1-\epsilon)\) and \(B(2-\epsilon,2-\epsilon)\). Expanding them gives
\[
 M(0)=-\frac{11}{6}C_A+\frac23 n_fT_R,\qquad
 M'(0)=-\frac{67}{18}C_A+\frac{10}{9}n_fT_R .
\]
`integrated_gluon_cut(nf,nc)` returns these two numbers. The second is the finite contribution of this regular moment when multiplied by \(1/\epsilon\). Soft terms, scales and the rest of the virtual amplitude are separate.

Momentum conservation in the splitting kernel fixes the endpoint coefficient \(\gamma_g=-M(0)\). The one-loop QCD coupling relation gives \(\beta_0=2\gamma_g\). The relative shift of \(g_s\) in modified minimal subtraction has pole coefficient \(g_s^2 M(0)/(16\pi^2)\). This is the model-scoped quantity `relative_coupling_uv`. An on-shell massless two-point integral by itself is scaleless. A gluon field counterterm must still be specified in the chosen scheme. Threshold matching for massive flavors is separate.

## Infrared poles on the Born color state

Supply only the colored legs. For every unordered pair, give \(s_{ij}=2p_i\cdot p_j\) in the all-incoming convention and the action \(T_{ij}=\mathbf T_i\cdot\mathbf T_j\) on the Born state. The crossing signs of the color charges belong in this action. Singlet legs contribute no pairs. The input may instead be the scalar contraction \(\langle B|T_{ij}|B\rangle\).

In units of \(\alpha_s/(2\pi)\,(4\pi)^\epsilon/\Gamma(1-\epsilon)\) the ultraviolet-renormalized amplitude poles are
\[
 \sum_{i<j} T_{ij}\left[
 \frac{1}{\epsilon^2}+
 \frac{1}{\epsilon}\left(
 \log\frac{\mu^2}{-s_{ij}-i0}
 +\frac{\gamma_i/C_i+\gamma_j/C_j}{2}\right)\right].
\]
The soft exchange contributes the double pole with the pair-dependent scale. The collinear quark kernel after removing its soft endpoint is \(-C_F(1+z)\), giving \(\gamma_q/C_F=3/2\). For a gluon use \(\gamma_g/C_A\) from the cut. Color conservation distributes each single-leg term over its spectators. This implements the one-loop color operator of [Catani](https://arxiv.org/abs/hep-ph/9802439), with the continuation stated above. Timelike pairs acquire \(+i\pi\) inside the parentheses. Interference measurements alone are insensitive to this phase for real Born correlations.

For a singlet source with \(q,\bar q,g\), divide the three contractions by the Born weight. At \(N_c=3\) they are \(1/6,-3/2,-3/2\). The following example returns the interference poles relative to Born, still in the units above.

```cpp
using leg = hepcat::sm_loop::color_leg;
const std::vector<leg> legs{leg::fundamental,leg::fundamental,leg::adjoint};
const auto formula = symbolic_massless_virtual_poles(legs);
const auto poles = massless_virtual_poles(legs,
    {{0,1,2,1.L/6}, {0,2,3,-1.5L}, {1,2,5,-1.5L}}, 10, 5);
std::cout << formula.single_pole.latex() << '\n'
          << 2*poles.double_pole.real() << ' ' << 2*poles.single_pole.real() << '\n';
```

The C++ input uses zero-based indices. In the exported formula, `T1x2`, `s1x2`, `mu2` and `delta` denote the first pair’s color action, its signed invariant, the squared scale and a positive infinitesimal. The operator requires all pairs, including zero correlations. The caller is responsible for consistent color states. No initial-state parton densities or finite factorization terms are included.

`tests/checks/sm-gluon-loop.cpp` integrates the cut independently and compares both its symbolic and numerical forms, the strong coupling shift, and the independent massless quark-current poles. It also checks the complex continuation for crossed legs. The MadLoop comparison and cancellation against integrated real subtraction are in `tests/checks/sm-dipoles.cpp`.
