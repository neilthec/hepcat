# Three Higgs bosons on their mass shells

Each incoming two-component momentum matrix has determinant $M_h^2$
and the three matrices sum to zero. This requires complex momenta.
The scalar coefficient depends only on these invariants. The linked
SPINAS export checks the supplied matrices and uses generated C++
arithmetic for the loop. It assigns no physical decay width.

~~~cpp
#include "sm_cubic_scalar_spinas.hpp"

using namespace hepcat::sm_loop;
const hepcat::model sm("models",1,"SM",4);
const higgs_formula vertex(sm,3);
const auto one_loop = vertex.renormalized();
const auto tex = one_loop.latex_compact();
const auto wl = one_loop.mathematica_compact();
const auto point = vertex.evaluate(model_ew_inputs(sm),{});
const auto born = point.total.tree;
const auto correction = point.total.finite;
~~~

The symbolic correction is the sum of the sewn proper amplitude and
the on-shell counterterm. The tree is separate. Retain the dependence
on the integration dimension through the pole subtraction. For equal
invariants $s$ and equal internal squared masses $a$, the triangle
denominator in radial coordinates is $a-s/3+sr^2/2-i0$. The evaluator
integrates the radius first. The leading singularity at $s=3a$ is
reported explicitly. Above $4a$ only a short angular interval
contributes to the imaginary part for small $a/s$. Its length is
computed directly to preserve the light-fermion discontinuity.

~~~sh
"$build/hepcat-loop-formulas" models sm hhh.loop mathematica
out=tests/results/cubic
"$build/hepcat-sm-loop" models cubic-scalar --spinas "$out"
cmake -S "$out" -B "$out/build" -DHEPCAT_BUILD="$build" -DSPINAS_ROOT="$SPINAS_ROOT"
cmake --build "$out/build" --parallel 2
"$out/build/cubic-run" models
ctest --test-dir "$build" -R '^sm_closed_hhh' --output-on-failure
~~~

At the model masses, after removing the common factor of $i$, the tree
is $-192.73469726$ GeV. The correction is
$(7.71686864-0.0000315801433\,i)$ GeV. The
[independent reference](../../tests/checks/closed-hhh-reference/README.md)
documents the two-scale signed comparison and the binary128 COLLIER
checks. Real-momentum MadLoop phase space does not include this point.
