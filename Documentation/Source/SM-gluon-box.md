# A finite gluon primitive from a dimensionally regulated cut

For four gluons of one helicity, the tree vanishes and the one-loop primitive is finite. A strictly four-dimensional cut would miss the answer. The C++ implementation keeps four-dimensional external spinors and integrates the orthogonal loop momentum in dimensional regularization. It follows [Brandhuber, McNamara, Spence and Travaglini, Sec. 3.1](https://arxiv.org/pdf/hep-th/0506068#page=9).

## From an ordered primitive to the color-summed result

Include `sm_gluon_loop.hpp` and call `sew_gluon_scattering(sm,nf,+1)` or
`sew_gluon_scattering(sm,nf,-1)`. The fundamental flavors counted by
`nf` are all massless. Massive quark loops are excluded from this example.
The returned `amplitude` includes the fourth power of the model coupling
and the color tensor. Use `square(alpha_s)` for its real-momentum color
sum at fixed helicity. No spin or color average or identical factor is
included. The spinors are in all-incoming order.

The [one-loop color decomposition](https://arxiv.org/pdf/hep-ph/9602280#page=10)
uses generators with unit trace normalization. Each adjoint generator
acts on a fundamental matrix by the difference between multiplication
on the left and on the right. Expanding the ring gives a sum of single
and double traces, with the dual line in reverse order. We take half
the adjoint trace and subtract one fundamental trace per massless
quark flavor in each cyclic order. All six phases agree for these four
helicities by momentum conservation. HEPCAT restores the generator
normalization and contracts the sum of the tensors with its conjugate
using exact SU(3) color flows.

The [MadLoop reference](../../tests/checks/gluon-madloop/) contains 18
fixed-helicity squares for six massless quarks. This tests the relative
weights, including interference. A square does not determine the
overall phase.

## Which primitive is computed?

Use a fixed cyclic order and strip the color factor and \(g_s^4\). In the supersymmetric decomposition of the pure Yang-Mills primitive the supersymmetric amplitudes vanish for these helicities. This leaves the complex scalar primitive, with both orientations. The scalar is a device for computing the gluon contribution. Quark contributions, color dressing and polarization sums are separate. This reduction is specific to the helicity sector.

```cpp
#include "sm_gluon_box.hpp"
#include <iostream>

using namespace hepcat::sm_loop;
const auto positive = same_helicity_box(+1);
std::cout << positive.adjacent.latex() << '\n'
          << positive.cut.plain_text() << '\n'
          << positive.finite.mathematica(false) << '\n';
const auto negative = same_helicity_box(-1);
```

## Two neighboring insertions

Write \(\mu_\perp^2=-\ell_\perp^2\). On the massless cut in \(4-2\epsilon\) dimensions the four-dimensional loop dyad \(L\) satisfies \(\det L=\mu_\perp^2\). The positive-helicity three-point insertion is
\[
 c_i=\frac{\langle q_i|L|i]}{\langle q_i i\rangle}.
\]
Both sides of the insertion have the same determinant. Thus \(\langle i|L|i]=0\), so \(L|i]\) is proportional to \(|i\rangle\). Its coefficient \(c_i\) is independent of \(q_i\). Changing \(L\) by \(p_i\) also leaves \(c_i\) unchanged, since \(p_i|i]=0\). Take the same dyad between corners \(i\) and \(j\) for both insertions.

Contract the two output columns antisymmetrically. With the two-component antisymmetric matrix \(E\) one has \(L^T E L=(\det L)E\). The two kinds of brackets raise opposite ends in HEPCAT. Consequently
\[
 c_i c_j\langle ij\rangle=-\det L\,[ij].
\]
For negative helicity transpose the common dyad and exchange the brackets. The symbolic code first contracts the entries of an arbitrary dyad and then imposes the determinant on the cut. The objects `adjacent` and `cut` retain `muPerp2` explicitly. With four positive helicities they are
\[
 -\mu_\perp^2\frac{[12]}{\langle12\rangle},\qquad
 \mu_\perp^4\frac{[12][34]}{\langle12\rangle\langle34\rangle}.
\]
Here one orientation has been kept. For this case the lower cuts give the same box, as checked in [Eqs. (3.13) to (3.16)](https://arxiv.org/pdf/hep-th/0506068#page=11). The code uses this known completeness result. A quadruple cut alone would generally leave other integrals undetermined.

## The finite term

The orthogonal integral with two powers of \(\mu_\perp^2\) contributes \((-\epsilon)(1-\epsilon)\). The box in \(8-2\epsilon\) dimensions gives \(\Gamma(\epsilon)\) times the integral of a function tending to 1 over the three-dimensional parameter simplex. Its volume is \(1/3!\). Thus
\[
 I_4[\mu_\perp^4]=(-\epsilon)(1-\epsilon)I_4^{8-2\epsilon}
 =-\frac16+O(\epsilon).
\]
Including both scalar orientations gives
\[
 A_4^{(1)}(+,+,+,+)=-\frac{i}{48\pi^2}
 \frac{[12][34]}{\langle12\rangle\langle34\rangle}.
\]
The all-negative expression exchanges square and angle brackets and retains the same overall \( -i\). These are known rational amplitudes.

`same_helicity_box_amplitude(legs,h)` accepts four `box_spinors` objects in cyclic order. Each holds the two components of each of `angle` and `square`, in the same convention as HEPCAT’s numerical evaluator. The caller supplies momentum-conserving data and nonsingular denominators. Complex spinors are supported. For real momenta with the usual phases, both bracket ratios have unit modulus. Only in this case use `same_helicity_box_squared(h)` for the stripped absolute square. A signed amplitude comparison tests additional information beyond that absolute square.

## Checks

`tests/checks/sm-gluon-box.cpp` builds complex momentum-conserving cuts. The test evaluates the four separate corner insertions with independent references, changes the side of each cut used for the insertion and checks the adjacent pair and full product against the exported expressions. It compares the integrated result with the cyclic formula of [Eq. (3.4)](https://arxiv.org/pdf/hep-th/0506068#page=9) and checks parity and cyclic invariance on real momenta.

A separate calculation uses HEPCAT’s polynomial loop integrator with a fourth power of the orthogonal momentum. Distinct spacelike external shifts avoid the generic integrator's massless endpoint checks. Only the ultraviolet residue of the shifted integral contributes here, so this volume check is independent of those shifts.
