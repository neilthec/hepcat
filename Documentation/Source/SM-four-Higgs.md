# Four-Higgs scattering with the model masses

Choose model 1, stable external states, a diagonal mixing matrix and
the Thomson charge. The signed one-loop correction includes the
proper four-scalar product, corrections to both three-point ends,
internal two-point insertions and the first variation of the full tree.
The overall common factor of $i$ is removed.

~~~cpp
#include "sm_four_higgs_spinas.hpp"
#include "sm_scalar_master.hpp"

using namespace hepcat::sm_loop;
const hepcat::model sm("models",1,"SM",4);
const higgs_formula f(sm,4);
const auto expression = f.renormalized();
const auto wl = expression.mathematica_compact();
const auto tex = expression.latex_compact();
const auto in = model_ew_inputs(sm);
const long double s = 500.L*500, z = .4L, a = (s-4*in.mh*in.mh)/2;
const auto out = f.evaluate(in,{s,-a*(1-z),-a*(1+z)},collier_scalar_master);
write_four_higgs_spinas(sm,"tests/results/hhhh");
~~~

Link the numerical user program to hepcat_sm_loop and hepcat_qed_nlo
with COLLIER. The latter provides the scalar integrals. For direct
generation from the example drivers use

~~~sh
"$build/hepcat-loop-formulas" models sm hhhh.loop mathematica
out=tests/results/hhhh
"$build/hepcat-sm-loop" models four-higgs --spinas "$out"
cmake -S "$out" -B "$out/build" -DHEPCAT_BUILD="$build" -DSPINAS_ROOT="$SPINAS_ROOT"
cmake --build "$out/build" --parallel 2
"$out/build/four_higgs-run" models
ctest --test-dir "$build" -R '^sm_(four_higgs|higgs_scattering)' --output-on-failure
~~~

The export includes generated arithmetic in higgs4.hpp. Use
higgs_spinas(sm,model_ew_inputs(sm)) and call set_momenta with
positive-energy momenta on all four legs. The signed tree and loop
have no symmetry factor. The integrated weights amp2 and virtual_amp2
include the factor of one half for identical final particles.

At 500 GeV and cosine 0.4 the tree is $-0.18121799$ and the
correction is $0.13237093+0.12282706i$.
The [Feynman](../../tests/checks/closed-hhhh-reference/README.md)
and [MadLoop](../../tests/checks/closed-hhhh-madloop/README.md)
calculations test three energies on both sides of the top pair
threshold, both signs of the angle cosine and two subtraction scales.
Compare the full renormalized result. The individual bare and local
pieces can differ between conventions.

## Forward and backward scattering

Take the remaining three loop shifts to be zero, $p$, and $q$, with
equal mass squared $a$. Cancelling one denominator can leave a factor
$d_r=(k+r)^2-a$ in the numerator. Use $d_r=d_0+2(k,r)+r^2$.
Integration gives a bubble, $r^2 C_0$ and
$2(p,r) C_1 + 2(q,r) C_2$. The last two coefficients have parameter
weights $-x,-y$ for positive shifts. No inverse Gram determinant is
needed. For a bubble with two momentum insertions we retain the
$x^2$ moment directly. Both the C++ writer and the symbolic evaluator
read these same expressions.

The scalar box itself needs care near coincident lines. For four equal
external squares $h$ combine two parameters as $Xz,X(1-z)$. For
transfer $t$ the polynomial changes by $-d X^2$ with $d=t z(1-z)$.
At fixed $z$ this is a triangle with one doubled line of squared
mass $b=a-d$ and adjacent squares $h-d$. With

$$
 K(s,a,b)=\int_0^1 \frac{dx}{a(1-x)+bx-sx(1-x)-i0},
$$

the doubled-line integral is

$$
 \frac{(4a-s)K(s,a,a)-2(2a-h)K(h-d,a,b)}
      {2[b(4a-s)-(2a-h)^2]}.
$$

This follows by integrating the derivative of the reciprocal triangle
polynomial over its three faces. Integrate over $z$ without changing
$t$. The numerical routine uses this form near coincidence only when
the edge integrals and the reduction are nonsingular. It retains
the imaginary part across an open cut. Away from this region the
usual scalar provider is used. The ordinary scattering grid and the
forward grid use the same model and counterterms.

Run `ctest --test-dir "$build" -R '^sm_four_higgs_' --output-on-failure`.
The tests inspect the symbolic inverse factors, compare two independent
reference sets and run the generated SPINAS client. The additional
[reference grid](../../tests/checks/closed-hhhh-reference/forward.csv)
uses both signs of the scattering cosine at 300, 500 and 800 GeV with
$1-|\cos\theta|=10^{-9},10^{-10},10^{-11}$, respectively.
Exact zero transfer and three small negative transfers are continuity
checks, separate from these signed comparisons.
