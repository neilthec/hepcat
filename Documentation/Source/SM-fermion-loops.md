# Fermion two-point amplitudes in the Standard Model

The [C++ implementation](../../csource/sm_fermion_loop.cpp) asks the
[one-loop planner](SM-one-loop.md) to close the open ends for each of the
six quarks, three charged leptons and three left-handed neutrinos. It
uses the elementary SM model, the diagonal quark mixing matrix, real
pole masses and the same canceled one-point function as the
[electroweak calculation](SM-ew.md). All internal widths vanish.

For example, an external top can leave a top and a photon, gluon, Z or
Higgs open, or it can leave a bottom and a W. The latter pair can go
on shell at the top mass. The complex two-point function retains this
cut. Only the real part enters the on-shell counterterms.

## Obtain the analytic result first

The [symbolic operator](../../csource/sm_fermion_symbolic.hpp) uses the
model's exact three-point factors and the chirality of the open brackets.
The masses and couplings remain model parameters. No numerical scale or
point is needed to sew, differentiate or print the result.

```cpp
#include "model.hpp"
#include "sm_fermion_symbolic.hpp"
#include <iostream>

int main() {
    using namespace hepcat::sm_loop;
    hepcat::model sm("models",1,"SM",4);
    const auto x=sew_fermion(sm,"e",fermion_sector::qed);
    std::cout << x.left.latex() << '\n';
    std::cout << x.mass_ct.plain_text() << '\n';

    // Optional numerical evaluation after the symbolic construction.
    const auto mass=evaluate_fermion(x.mass_ct,sm,0);
    std::cout << mass.uv << ' ' << mass.finite << '\n';
}
```

The example gives

$$
 \Sigma_L=\Sigma_R=\frac{e^2}{16\pi^2}(2-D) B_1(s,m_e^2,0),\qquad
 \Sigma_S=\frac{e^2}{16\pi^2}m_e D B_0(s,m_e^2,0).
$$

Omit the sector argument for the full SM. Use `left`, `right` and `scalar`
for the three coefficients and `mass_ct`, `left_ct` and `right_ct` for
the on-shell counterterms. Each is an exact `amp_expression`. Print `str()`
for the expression tree. `LoopS` is $s$ and `D` is the dimension.
`LoopB0` and `LoopB1` take the arguments $s,a,b$ in that order, using the
moment convention below. The `Prime` suffix means differentiation with
respect to the first argument. `LoopTadpole` takes a squared mass.
`LoopRealPart` performs the real subtraction. For the counterterms the
symbolic pole value has already replaced `LoopS`.

`evaluate_fermion` uses the same model scope, a numerical value of $s$
and optional `ew_inputs` and strong coupling. It keeps products of
$D-4$ with either pole. The [symbolic test](../../tests/checks/sm-fermion-symbolic.cpp)
evaluates each expression at two independent parameter sets and checks
all twelve fermions against the direct implementation.

## Using the direct numerical calculation

Include the following code in a C++ program linked with
`hepcat_sm_loop`. Run it from the HEPCAT root.

```cpp
#include "model.hpp"
#include "sm_fermion_loop.hpp"
#include <iostream>

int main() {
    using namespace hepcat::sm_loop;
    hepcat::model sm("models",1,"SM",4);
    fermion_loop calculate(sm);
    const auto top=calculate.on_shell("t",fermion_sector::electroweak);
    std::cout << top.mass.uv << ' ' << top.mass.finite << '\n';
    const auto electron=calculate.renormalized("e",-100,fermion_sector::qed);
    std::cout << electron.left.value.finite << '\n';
}
```

Use particle names from `models/prtcls1.mdl`, e.g. `t`, `e`, `ne`. The
fermion mass order in `ew_inputs` is `t,b,c,s,u,d,e,m,l`. The neutrino
masses are zero. All mass inputs and the subtraction scale have the
same units. The invariant argument is the squared momentum.
The one-argument constructor reads `model_ew_inputs(sm)` and
`model_alpha_s(sm)`, with the latter defined by \(G_G^2/(4\pi)\) for the
model parameter `GG`. Supplying just the electroweak inputs still
uses the model's strong coupling. The same defaults apply to
`evaluate_fermion` and `sm_counterterms::closed_fermions`.

The last argument of each evaluation selects the contributions.

* `qed` includes the photon.
* `qcd` includes the gluon, with the fundamental color factor.
* `weak` includes the W, Z and Higgs.
* `electroweak` combines `qed` and `weak`.
* `full` combines all of the above without double counting and is the default.

## Two-component products

Let $p=q+k$, $s=p^2$, $a=m_i^2$ and $b=M^2$, where $q$ is the momentum on
the internal fermion and $k$ is on the boson. The two spin sums leave a
mass $m_i$ between like ends or a momentum $q$ between unlike ends.
The open vector pairing gives $2\,\mathrm{tr}(m_i I)I$ for the mass and
$-2\,\mathrm{adj}(q)$ for the momentum, with the adjugate determined by
the orientation of the ends. With $D=4-2\epsilon$, the coefficients are
$D$ and $2-D$. Keep their terms of order $\epsilon$ through the pole
multiplication.

The massive spin sum also subtracts $k\,\mathrm{adj}(q)\,k/b$ and
$m_i k^2/b$. To reduce the first of these products, use

$$
 k\,\mathrm{adj}(q)\,k = 2(k,q)k-k^2 q=(s-q^2)k-k^2p.
$$

Write $q^2=(q^2-a)+a$ and $k^2=(k^2-b)+b$ *inside the integral*.
Canceling the first denominator leaves an odd integral over $k$.
Canceling the second leaves the one-pole integral $A(a)$.

In the normalization with the common factor $1/(16\pi^2)$ removed, define

$$
 B_n = \int_0^1 x^n\,dx\left[\Delta_{\rm UV}+
 \log\frac{\mu^2}{(1-x)a+xb-x(1-x)s-i0}\right],\qquad
 A(a)=a\left[\Delta_{\rm UV}+1+\log\frac{\mu^2}{a}\right].
$$

Here $A(0)=0$. After the shift, $q$ averages to $xp$ and $k$ to
$(1-x)p$. The coefficients of the external momentum and the internal
mass for the massive vector are consequently

$$
 K=(2-D)B_1+B_0+\frac{A(a)}b-\frac{s-a}b(B_0-B_1),\qquad
 H=(D-1)B_0-\frac{A(a)}b.
$$

They enter $\Sigma_L,\Sigma_R,\Sigma_S$ as $g_L^2 K$, $g_R^2 K$ and
$m_i g_Lg_R H$, respectively. For a photon or gluon keep only
$K=(2-D)B_1$ and $H=D B_0$. For the Higgs the scalar product leaves
$-B_1$ and $-B_0$, with equal Yukawa couplings at both ends.

## Mass and residue

In this convention the inverse momentum coefficients are $1-\Sigma_L$
and $1-\Sigma_R$, and the scalar coefficient is $-m-\Sigma_S$.
The unrenormalized functions and their derivatives with respect to $s$
come from `self_energy`. The call to `on_shell` returns the additive
mass shift `mass` and full field shifts `left` and `right`.

$$
 \delta m=-\mathrm{Re}\left[\frac m2(\Sigma_L+\Sigma_R)+\Sigma_S\right]_{s=m^2},
 \qquad
 \delta Z_{L,R}=\mathrm{Re}\left[\Sigma_{L,R}+m^2(\Sigma'_L+\Sigma'_R)
                           +2m\Sigma'_S\right]_{s=m^2}.
$$

The bare mass is $m+\delta m$. Each external end takes half its field
shift. The call to `renormalized` returns $\Sigma_{L,R}-\delta Z_{L,R}$
and $\Sigma_S+\delta m+m(\delta Z_L+\delta Z_R)/2$. A real subtraction
preserves the absorptive part. Pole subtraction on the external line
does not require every off-shell polynomial to cancel.

Each value and slope exposes `uv`, `ir` and complex `finite` fields.
The pole convention is $1/\epsilon-\gamma_E+\log(4\pi)$. For a massless
charged external state at zero invariant the scaleless gauge term retains
$-\Delta_{\rm UV}+\Delta_{\rm IR}$. The slope is undefined in this case.
Check `slope_defined` before using it. The massless residue needs only the
value. At an exact two-mass branch point the singular slope causes a domain
error.

## Checks

From the HEPCAT root, run

```sh
b=tests/results/fermion-loops
cmake -S csource -B "$b" -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=ON
cmake --build "$b" -j2 --target test_sm_fermion_loop
"$b/test_sm_fermion_loop" models
```

The [test](../../tests/checks/sm-fermion-loop.cpp) checks the poles and
residues for all twelve flavors, including an input where only the top
is massive. The reduced products are compared with direct angular
integration and with independent integration of the full two-by-two
matrix products. For the latter, $q_\perp=-k_\perp$ and
$q_\perp^2=-t^2$ give $t^2(2k+q)$ in the projected triple product and
$-t^2$ in the determinant. The top width also follows independently
from the two-body tree spin sum for a massless bottom.

The [MadLoop comparison](../../tests/checks/fermion-madloop/README.md)
uses the generated top and bottom mass, field and Yukawa counterterms.
For top-only masses it compares the UV and IR poles independently.
With a massive doublet the comparison uses their sum and the finite part. Changes of the one-point and external-field conventions
are confined to that comparison. These tests concern two-point amplitudes
and their subtractions. They do not establish a renormalized scattering
amplitude.
