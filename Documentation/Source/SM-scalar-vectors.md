# A scalar and two massive vector poles

The model 1 Higgs mass lies below both vector-pair thresholds. We keep
the three external particles on shell by continuing their momentum
dyads. With $E=M_h/2$, let $k=i\sqrt{M^2-E^2}$. The diagonal entries
of the two outgoing momenta are $(E+k,E-k)$ and $(E-k,E+k)$. The
longitudinal spin dyads have diagonal entries $(k+E,k-E)/M$ and
$(k-E,k+E)/M$. The common transverse axis has unit off-diagonal entries.
The two projections are called LL and TT.

~~~cpp
#include "sm_scalar_vectors.hpp"

using namespace hepcat::sm_loop;
const hepcat::model sm("models",1,"SM",4);
const auto f = sew_scalar_vectors(sm,"Z",true);
const auto tex = f.loop.latex_compact();
const auto wl = f.loop.mathematica_compact();
const auto x = evaluate_scalar_vectors(f,sm,model_ew_inputs(sm));
~~~

Use "W+" for the charged vector pair and false for TT. The tree,
proper product, on-shell variation and one-loop correction are separate.
Use the optional fourth argument for the boson or fermion sector.
The UV and IR coefficients are separate. In particular the W pair has
a soft photon pole. These continued coefficients define neither a
physical two-body width nor an inclusive real-emission result.

The sewing uses two-component spin products from the elementary model.
Each loop dyad entry can join one of the momentum shifts or close with
a complementary entry of another dyad. The orthogonal momentum powers
multiply contracted tensor moments. Keep $D=4-2\epsilon$ through
integration so that their finite contributions survive. The tensor
integrals use the same normalization as massive pair production.
The on-shell variation multiplies the tree by
$\delta M^2/M^2-\delta v/v+\delta Z_h/2+\delta Z_V$.

Configure with HEPCAT_SM_PAIR enabled and COLLIER available. Link
symbolic calls with hepcat_sm_loop and numerical calls with hepcat_sm_pair.

~~~sh
"$build/hepcat-loop-formulas" models sm hWW.TT.ct latex
out=tests/results/scalar-vectors
"$build/hepcat-sm-loop" models scalar-vectors --spinas "$out"
cmake -S "$out" -B "$out/build" -DHEPCAT_BUILD="$build" -DSPINAS_ROOT="$SPINAS_ROOT"
cmake --build "$out/build" --parallel 2
"$out/build/pair-run" models
ctest --test-dir "$build" -R '^sm_scalar_vectors' --output-on-failure
~~~

The generated hvv_project::vertex caches both coefficients. Its amp
method takes the two outgoing SPINAS momentum matrices followed by
their two polarization matrices. Use bilinear products throughout.
For any two transverse polarizations $X,Y$ and momenta $q,r$, set
$s=M_h^2$ and $a=4M^2(X\cdot r)(Y\cdot q)/[s(s-4M^2)]$. The result is
$a\,LL+[a(s/(2M^2)-1)-X\cdot Y]\,TT$ for these CP-even interactions.
The [independent checks](../../tests/checks/closed-hvv-reference/README.md)
cover 24 signed projections, including the separate sectors and the
on-shell shifts at two scales. Both calculations use COLLIER for the
integrals. A direct on-shell MadLoop decay is kinematically closed.
