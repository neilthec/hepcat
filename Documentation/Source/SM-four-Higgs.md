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
