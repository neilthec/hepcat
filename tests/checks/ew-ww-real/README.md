# A real photon in charged lepton annihilation to a W pair

The calculation gives the real tree amplitude for
$\ell^-\ell^+\to W^-W^+\gamma$ with stable W bosons and the charged
lepton mass of elementary model 1. It is one contribution to the
electroweak cross section. Integrating it down to zero photon energy
requires subtraction and the corresponding virtual correction.

## Obtain the two expressions and the SPINAS code

Choose a fresh output directory. From the checkout root run

~~~sh
b=tests/results/ww-real-build
out="$PWD/tests/results/ww-real-e"
cmake -S csource -B "$b" -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=ON
cmake --build "$b" -j2 --target hepcat-ww-real
"$b/hepcat-ww-real" models e "$out"
ctest --test-dir "$b" -R '^sm_ww_real_' --output-on-failure
~~~

Use `m` or `l` for a muon or tau beam. The separate analytic files
`plus.tex`, `minus.tex`, `plus.wl` and `minus.wl` refer to photon
helicity in the **all-incoming** order $\ell^-,\ell^+,W^+,W^-,\gamma$.
The massive spins are open. Load HEPCAT before reading a Wolfram expression.
Both outputs and the numerical code use the same two
[sewn expressions](../../../csource/sm_ww_real.cpp).

~~~cpp
#include "sm_ww_real.hpp"

const hepcat::model sm("models", 1, "SM", 4);
const auto family = hepcat::sm_loop::sew_ww_real(sm, "e");
const auto wolfram = family.front().expression.mathematica();
const auto tex = family.front().expression.latex();
~~~

`make_sewing_model` obtains the cubic products and local terms from
model 1. For each photon helicity `generation::sew_matched_trees` performs
the internal spin contractions and sums the products coherently.
No stored higher-point amplitude or reference model enters the construction.
The native tests form the amplitudes first, then use `screen_feynman` with
the independent CalcHEP model for signed comparisons. With seed 20261221,
64 draws per photon helicity and beam passed, 384 comparisons in all.

## Compare the generated project

Use a built copy of SPINAS. The standalone test compiles the actual
generated evaluator. It compares the electron project at four lepton
masses, changing the Yukawa and kinematic mass together. The three physical
masses and the 35 GeV diagnostic match the
[MadGraph fixture](../ew-ww-real-madgraph/README.md).

~~~sh
check=tests/results/ww-real-check
cmake -S tests/checks/ew-ww-real -B "$check" \
  -DHEPCAT_WW_EXPORT="$out" -DSPINAS_ROOT="$PWD/../spinas" \
  -DCMAKE_BUILD_TYPE=Release
cmake --build "$check" -j1
ctest --test-dir "$check" -V
~~~

The general tree exporter takes **physical momenta** and **analytic spin
labels** for this process. The helper below changes all three outgoing
helicity signs. The order is $\ell^-,\ell^+,W^-,W^+,\gamma$.
The following event has physical photon helicity $+1$.

~~~cpp
#include "process.hpp"
#include "sm_ww_real_phase.hpp"

hepcat_generated::ww_real p;
p.set_widths_enabled(false);
const auto event = hepcat::sm_loop::radiative_pair<ldouble>(
    p.masses()[0], p.masses()[2], 500, .19, .35, -.64, .7);
p.set_momenta(event.momenta);
const auto h = hepcat::sm_loop::ww_real_spins({-1,1,0,0,2});
const auto amplitude = p.amp(h);
const auto averaged = p.amp2();
~~~

The comparison uses widths zero and $\sqrt{s}=200,500,1000$ GeV. Every
fixed-spin norm enters separately. The averaged value sums all 72
squares and divides by four. There is no flux or identical-particle
factor in the values compared.

| Test | Cases | Largest relative difference |
|---|---:|---:|
| Generated SPINAS vs MadGraph, fixed spins | 1,728 | $2.21\times10^{-11}$ or less |
| Generated SPINAS vs MadGraph, averaged | 24 | $3.80\times10^{-14}$ or less |
| Explicit spin sum vs optimized evaluator | 24 | $1.96\times10^{-14}$ or less |
| Soft coefficient vs independent Born result | 36 | $5.53\times10^{-12}$ or less |

## Phase space and the soft limit

In the beam center of mass set $E=\sqrt{s}$, $k_{\max}=(s-4M_W^2)/(2E)$
and $k=r k_{\max}$, with $0<r<1$. The photon travels along $+z$.
Let $z,\phi$ be the polar cosine and azimuth of the negative lepton.
In the pair rest frame $c$ is the polar cosine of the $W^-$ with azimuth
zero. Factor the three-body phase space into two two-body measures and
$dM^2/(2\pi)$ with $M^2=s-2Ek$. After integrating the common azimuth,

$$
\frac{d\Phi_3}{dr\,dz\,dc\,d\phi}
=\frac{k_{\max}k}{128\pi^4 M}\sqrt{\frac{M^2}{4}-M_W^2}.
$$

This is `event.jacobian`. Its massless integral is $s/(256\pi^3)$.
The incoming flux divisor is $2s\sqrt{1-4m_\ell^2/s}$.

In the soft limit each opposite-charge pair contributes two ends.
For speed $\beta$ and polar cosine $u$, their transverse sum in units
of $e/k$ has magnitude

$$
\frac{\beta\sqrt{1-u^2}}{1-\beta u}
+\frac{\beta\sqrt{1-u^2}}{1+\beta u}
=\frac{2\beta\sqrt{1-u^2}}{1-\beta^2u^2}.
$$

The incident and outgoing pairs have opposite signs. Square the
difference of the two projections, retaining their relative azimuth
$\phi$, and multiply by $e^2$ and the Born spin average. This gives
the expected limit of $k^2\overline{|\mathcal M_{\rm real}|^2}$.
The test uses the [independent Born column](../ew-ww-madloop/README.md)
at each of 18 points. For two photon directions we choose $\phi$
to hold the Born angle fixed and extrapolate quadratically from
$r=10^{-4},2\times10^{-4},4\times10^{-4}$. This tests the leading
soft singularity. It does not test a finite subtracted integral.
