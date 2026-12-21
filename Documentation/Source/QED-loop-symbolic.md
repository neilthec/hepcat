# QED two-point amplitudes and electron form factors in C++

Use the elementary QED model and link against `hepcat_qed_loop`. The formulas
can be inspected before assigning a charge, a mass or an invariant.

```cpp
#include "qed_loop_symbolic.hpp"
#include <iostream>

int main() {
    using namespace hepcat::qed_loop;
    hepcat::model qed("models", 3, "QED", 3);
    auto f = sew_two_point(qed, spin_scheme::conventional);
    std::cout << f.bare.A.latex() << '\n'
              << f.bare.B.plain_text() << '\n'
              << f.bare.Pi.mathematica(false) << '\n'
              << f.delta2.latex() << '\n';

    // Electron mass, charge, photon mass, heavy regulator mass and scale.
    parameters p{1, 0.3L, 0.25L, 8, 1};
    auto result = f.evaluate(p, 5);
    std::cout << result.on_shell.Pi << '\n';
    p.photon_mass = 0;
    auto z = evaluate_two_point(f.delta2, qed, p, 1);
    std::cout << z.uv << ' ' << z.ir << ' ' << z.finite << '\n';
}
```

## Spinor products and scalar integrals

For the electron, use the momentum bispinor times `A` between unlike
ends and the electron mass times `B` between like ends. The two chiral
orientations have equal coefficients. For the photon, `Pi` multiplies
the transverse product. A photon exchange receives the correction
\(-\Pi\). The external invariant \(s\) is independent of \(m^2\).

The two minimal emission amplitudes in model 3 give the common weight
\(e^2\) after dividing each coefficient by \(\sqrt{2}\). The spin sum
on a like-end link gives \(m\) times the identity. For the other link
it gives the momentum bispinor. Closing the charged ends takes twice
the trace in the first case and minus twice the adjugate in the second.
After the loop momentum shift, the latter carries a factor of \(x\).
In the photon product the closed-line sign cancels the minus sign in
the shifted product of momenta. The two chiral traces leave \(8x(1-x)\).

Write \(u=m^2\), \(v=\lambda^2\) and define

\[
 B_n(s,u,v)=\int_0^1 dx\,x^n\left[
 \Delta_{\rm UV}+\log\frac{\mu^2}{(1-x)u+xv-sx(1-x)-i0}\right].
\]

Here \(\Delta_{\rm UV}=1/\epsilon_{\rm UV}-\gamma_E+\log(4\pi)\).
In particular, \(B_1\) is the moment with weight \(+x\). A prime
denotes differentiation with respect to \(s\). The three bare
projections are

\[
\begin{aligned}
 A(s)&=\frac{e^2}{16\pi^2}(2-D_s)B_1(s,u,v),\\
 B(s)&=\frac{e^2}{16\pi^2} D_s B_0(s,u,v),\\
 \Pi(s)&=\frac{e^2}{2\pi^2}\left[B_1(s,u,u)-B_2(s,u,u)\right].
\end{aligned}
\]

The default `spin_scheme::dimensional_reduction` uses \(D_s=4\).
With `spin_scheme::conventional`, \(D_s=4-2\epsilon\) and the
\(\epsilon\) coefficient multiplies the poles before taking the
finite part. Both choices integrate in \(4-2\epsilon\) dimensions.

## Subtractions and numerical evaluation

The expressions `mass_shift`, `delta2` and `delta3` follow the
conventions \(m_0=m-\Delta m\) and \(Z_i=1+\delta_i\). They are

\[
\begin{aligned}
 \Delta m&=m[A(u)+B(u)],\\
 \delta_2&=A(u)+2u[A'(u)+B'(u)],\\
 \delta_3&=-\Pi(0).
\end{aligned}
\]

The fields of `on_shell` give \(A-\delta_2\),
\(B+\delta_2-\Delta m/m\) and \(\Pi+\delta_3\) at any chosen
\(s\). The pole conditions therefore fix the subtraction while
allowing the user to evaluate the off-shell product.

* `evaluate_two_point(expr, qed, p, s)` returns separate complex UV
  and IR coefficients and the finite part. It handles the massless
  photon directly. At \(s=u\), the soft endpoint gives
  \(B_n'(u,u,0)=-[\Delta_{\rm IR}/2+H_{n+1}+\log(\mu^2/u)/2]/u\),
  where \(H_k=\sum_{j=1}^k 1/j\). The separate IR pole is essential
  for the field subtraction.
* `f.evaluate(p, s)` evaluates the dimensional formulas with positive
  photon mass in the original `dimensional_result` format.
* `f.evaluate_regulated(p, s)` also evaluates the finite
  Pauli-Villars expressions in `regulated` and `pv_subtracted`.
  For the electron subtract the same product with
  \(\lambda\to M\). For the photon sum the products with charged
  squared masses \(u,M^2,2M^2-u\) and weights \(1,-2,1\).
  Use \(M>\max(m,\lambda)\). The corresponding shifts are available
  as `pv_mass_shift`, `pv_delta2` and `pv_delta3`.

The evaluator integrates the logarithms using the roots of the quadratic
and retains the upper boundary value at a cut. For the slope at positive
photon mass it integrates the real differentiated moment, checking
convergence under refinement. Use `LoopS`, `LoopLambda` and `LoopPV`
for the external invariant, photon mass and heavy mass in FullForm.
The charge and electron mass retain the scope of the input model.

The regression in `tests/checks/qed-loop-symbolic.cpp` compares these
expressions with both numerical routes in `two_point`. Those routes
also open the four-fermion amplitude in model 4. The test covers
spacelike and timelike momenta, the thresholds, both spin prescriptions,
the finite regulator and the separate soft pole.

## On-shell electron form factors

With the same `qed` model, form the two exact parameter densities
before choosing any masses or a transfer.

```cpp
auto f = hepcat::qed_loop::sew_form_factors(qed);
std::cout << f.F1_minus_one.latex() << '\n'
          << f.F2.mathematica(false) << '\n';
hepcat::qed_loop::parameters p{1, 1, 0.5L, 8, 1};
auto at = f.sample(p, -2.25L, 0.15L, 0.35L);
auto integrated = f.integrate(p, -2.25L, 48);
```

The incoming electron carries \(p\), the outgoing electron \(p'\) and
the incoming photon \(q=p'-p\), with \(s=q^2\). Strip the common
tree coupling \(-e\). Call the original two-component photon insertion
\(V(a)\) and the like-end overlap \(S\). The loop correction between
on-shell spinors is
\[
 V(a)[F_1(s)-1]+T(a)F_2(s),\qquad
 T(a)=V(a)-\frac{a\cdot(p+p')}{2m}S.
\]

The projection uses the ordered product after both internal spin
sums. Give the two electron links weights \(x,y\) and let
\(z=1-x-y\) be the photon weight. Shifting the loop momentum leaves
\(A=(1-x)p'-yp\) and \(B=(1-y)p-xp'\). Closing the unlike ends
reverses their order to \(B_i a_{1-i} A_i\). For the term
\(p_i a_{1-i}p'_i\), moving both momenta to the ends gives
\((s-3m^2)V(a)+2m\,a\cdot(p+p')S\). The reverse order gives
\(m^2 V(a)\). Add the repeated momenta and the like-end trace,
average under \(x\leftrightarrow y\), and use the relation for
\(T(a)\) above. The odd term drops out under this symmetric integral.

With \(D_s=m^2(1-z)^2-sxy+z\lambda^2\) and
\(B_s=(1-x)(1-y)s+(1-4z+z^2)m^2\), the results are
\[
\begin{aligned}
 F_1(s)-1 &=\frac{e^2}{16\pi^2}\int_0^1 dx\int_0^{1-x}dy\,
  2\left[\log\frac{D_0}{D_s}+\frac{B_s}{D_s}-\frac{B_0}{D_0}\right],\\
 F_2(s) &=\frac{e^2}{16\pi^2}\int_0^1 dx\int_0^{1-x}dy\,
          \frac{4m^2z(1-z)}{D_s}.
\end{aligned}
\]
Here the subscripts 0 mean zero transfer. The two expressions returned
by the library include the prefactor and omit only the triangle integration.
The symbols `LoopX[1]`, `LoopX[2]` and `LoopX[3]` denote \(x,y,z=1-x-y\).
The charge subtraction
removes the scale dependence. There is no magnetic subtraction.

Both numerical functions return \((F_1-1,F_2)\) in this order.
`sample` evaluates the densities. `integrate` uses \(x=tu, y=t(1-u)\)
with measure \(t\,dt\,du\). Check refinement by increasing the order.
The real integration chart requires \(s<4m^2\) and a positive photon
mass for nonzero transfer. At zero transfer the massless photon limit
gives \(F_1(0)=1\) and \(F_2(0)=e^2/(8\pi^2)\).

This projection supplies a check on the unprojected constructor.
The regression compares two independent spin probes in the frame
with electron spatial momenta \(-k\) and \(+k\) along the third axis.
For a time probe preserving spin, \((V,T)=(2m,-2k^2/m)\).
For a transverse spin flip, \((V,T)=(2k,2k)\).
Multiplying by \(-e\) restores the normalization of `one_loop`.

## Small momentum transfer

For the on-shell photon subtraction, the almost equal constant parts
of the two bubbles must cancel before rounding. The symbolic evaluator
keeps the origin value separate and integrates the powers of
$-\log[1-(s/m^2)x(1-x)]$ as beta integrals near zero. The two numerical
checks use a logarithm evaluated with `log1p` and a subtraction inside
the dispersion integral, respectively. At $m=1$ and $e=4\pi$,
$\Pi_R(s)/s$ approaches $4/15$ from both signs of $s$. The exact
subtraction $\Pi_R(0)=0$ leaves the physical photon pole intact.
