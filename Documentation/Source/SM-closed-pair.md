# On-shell vertices below pair threshold

HEPCAT continues a neutral spin-zero or spin-one coupling to equal
massive fermions. Model 1 has two such top vertices. Set the widths
to zero and use the pole masses, the Thomson charge and a diagonal
mixing matrix. With $E=M/2$ the required root on the upper rim is
$k=i\sqrt{(m-E)(m+E)}$. The two-component spinors contain
$f=\sqrt{E+k}$ and $g=m/f$. Continue the dual spinor on the same
sheet. Complex conjugation of the continued coefficients would
interchange $f^2$ and $g^2$. The open $bW$ cut of a top leg remains
in the calculation. We take the real part for the on-shell mass and
residue subtractions.

~~~cpp
#include "model.hpp"
#include "sm_closed_pair.hpp"
#include "sm_closed_pair_spinas.hpp"

using namespace hepcat::sm_loop;
const hepcat::model sm("models",1,"SM",4);
const auto vertex = sew_closed_pair(sm,"Z","t");
const auto x = closed_pair_helicity(vertex,sm,-1,1);
const auto tex = x.ew.latex_compact();
const auto wl = x.qcd.mathematica_compact();
const auto values = evaluate_closed_pair(vertex,sm);
write_closed_pair_spinas(sm,"tests/results/continued");
~~~

The symbolic Born, electroweak and gluon coefficients refer to a single
matching color. The two spin labels count twice the spin on each
continued axis. The parent projection is half their difference. The
scalar vanishes for opposite spins. The common Born coefficient in the
numerical result is stored in the electroweak entry. Only quarks have
a gluon correction. The evaluator requires $0<M<2m$. For an open
channel use [the decay interface](SM-decay-current.md).

~~~sh
"$build/hepcat-loop-formulas" models sm closedpair.Z.t.-1.1.ew latex
out=tests/results/continued
"$build/hepcat-sm-loop" models closed-pairs --spinas "$out"
cmake -S "$out" -B "$out/build" -DHEPCAT_BUILD="$build" -DSPINAS_ROOT="$SPINAS_ROOT"
cmake --build "$out/build" --parallel 2
"$out/build/closed_pair-run" models
~~~

The linked client uses SPINAS for the real spin rotation alone. It
keeps the imaginary momentum in the analytic spinor products. There
is no corresponding physical decay rate or real-momentum MadLoop
sample. The [signed reference](../../tests/checks/closed-pair-reference/README.md)
tests both scales, all spins, pole coefficients and the complex finite
part independently. Run the direct and compiled checks with

~~~sh
ctest --test-dir "$build" -R '^sm_closed_pair' --output-on-failure
~~~
