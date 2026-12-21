# Open fermion lines, real radiation and gluon loops

Start with the elementary SM model. Neither a higher-point amplitude catalog
nor an external matrix-element program is needed for these calculations.
From the repository root run

~~~sh
b=tests/results/sm-open
cmake -S csource -B "$b" -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=ON
cmake --build "$b" -j2 --target hepcat-sm-loop hepcat-loop-formulas
"$b/hepcat-sm-loop" models qcd
"$b/hepcat-loop-formulas" models sm b.Z.momentum latex
"$b/hepcat-loop-formulas" models sm b.h.scalar mathematica
"$b/hepcat-loop-formulas" models sm b.t.W+.axialMomentum plain
"$b/hepcat-loop-formulas" models sm gluon.box latex
~~~

With model 1 the example uses fixed alpha_s = 0.0992879359 from GG,
zero widths, pole masses
and the parent mass for the scale. It prints the tree and inclusive
widths for the bottom pair from the Higgs and Z and for top decay.
It also prints the color sum at fixed helicity for four gluons in the
six-massless-flavor limit. That example uses a separate mass assumption.

## Sew before assigning numbers

~~~cpp
#include "model.hpp"
#include "sm_open_line.hpp"
#include <iostream>

using namespace hepcat::sm_loop;

void example(const std::string& models) {
    hepcat::model sm(models,1,"SM",4);
    const auto z = sew_open_line(sm,"b","Z");
    std::cout << z.primary.finite.latex() << '\n';
    std::cout << z.momentum.finite.mathematica() << '\n';

    auto in = model_ew_inputs(sm);
    const auto vertex = evaluate_open_line(z,sm,in.mz*in.mz,in);
    const auto v = decay_projection(vertex);
    const auto rate = inclusive_pair(z,sm,in.mz*in.mz,in);
    std::cout << v.born << " " << v.ratio.finite << " " << rate.width << '\n';

    const auto w = sew_open_line(sm,"b","t","W+");
    in.scale = in.masses[0];
    const auto top = inclusive_transition(w,sm,in.mw*in.mw,true,in);
    std::cout << top.width << '\n';
}
~~~

The first two species in the transition overload denote the outgoing
fermion and the species of the incoming fermion. The corresponding
incoming model row in this example is b, T, W+. Use `false` in
`inclusive_transition` for decay of the vector. The input s is always
the invariant of the current. For an incoming top this is MW squared.

The planner selects the triangle with a massless vector between the two
external ends. Substitution of the on-shell spin sums leaves alternating
two-component matrices and their adjugates. Adjacent insertions can be
exchanged by the identity X adj(Y) + Y adj(X) = 2(X,Y). The two external
mass relations terminate this recursion. The angular trace of the shifted
loop momentum is kept in D = 4 - 2 epsilon through multiplication by the
ultraviolet pole. The two field halves and, for a diagonal Yukawa
interaction, the mass shift are in the on-shell scheme of
[the fermion two-point calculation](SM-ew.md).

Each coefficient is an `amp_expression`. The `primary` multiplies the
scalar tree or the vector sum of the two chiral insertions. The
`axial` coefficient multiplies their difference. The additional
`momentum` and `axial_momentum` terms multiply the corresponding like-end
spin products times (p,a) for the polarization a of the current.
The latter vanishes at equal masses. Use the primary coupling for
`momentum` and the axial coupling for `axial_momentum`.
`loop_factor` contains the exchange coupling and Casimir divided by
16 pi squared. The four fields `uv`, `double_pole`, `single_pole` and
`finite` are additive. At rate level the virtual interference is twice
`loop_factor` times `born` times the real part of `ratio`. All poles
use (4 pi)^epsilon / Gamma(1-epsilon). The spinor coefficients remain
complex after evaluation. The MadLoop virtual comparison tests their
real interference with the tree.

The output symbols use p squared = M squared, p' squared = m squared
and b = (1-u) M squared + u m squared - s u(1-u) - i0.
All parameter integrals below run from 0 to 1.

| Name | Meaning |
|---|---|
| LoopS | s = (p'-p) squared |
| LoopJ0 | integral of 1/b |
| LoopJ1 | integral of u/b |
| LoopJLog | integral of log(mu squared/b)/b |
| LoopLog | integral of log(mu squared/b) |
| LoopMassLog | log(mu squared/(m M)) |
| LoopLightLog | log(mu squared/(-s-i0)) |

The time-like moments use a rapidity contour with the physical cut.
The exact pair threshold is singular. For an exactly massless current
request the two-massless projection explicitly, for example
`sew_open_line(sm,"u","Z",fermion_sector::qcd,true)` or
`sew_open_line(sm,"u","d","W-",true)`. Use the existing
[light-quark rates](SM-one-loop.md#inclusive-qcd-corrections-to-light-quark-currents)
for exactly massless decays. A single massless end and a single massive
end require a separate collinear projection and are rejected.
For a charged lepton use a diagonal current and `fermion_sector::qed`.
This option computes photon exchange on the line.

## Rates and scope

The two massive rate functions combine the virtual correction, the
dimensionally integrated soft subtraction and the finite real remainder.
The latter uses the exact angular moments of the real spin sums. The
soft energy is a fraction of the maximum allowed energy. Vary it between
zero (excluded) and one to test that the sum is invariant. The components
are in units of twice the loop factor times the tree width. Widths are in
GeV. For very light fermions the integrator resolves the peaks by using
rapidity. The examples test pole-mass perturbation theory at fixed coupling.
They omit higher orders, running Yukawa effects and weak radiative corrections.

* [Equal-mass emission](SM-real-pair.md) and [unequal-mass emission](SM-real-transition.md)
  give the real squares and crossing conventions.
* [Gluon cuts](SM-gluon-loop.md) give the helicity density, coupling
  counterterm and virtual poles with external massless color charges.
* [Massless dipoles](SM-dipoles.md) implement final-state subtraction with
  colorless initial states. The user supplies the correlated Born products.
* [The finite box](SM-gluon-box.md) gives the equal-helicity primitive
  and its color sum.

The current insertion is a color singlet. The virtual exchange is a
gluon or a photon. The calculation does not include virtual weak
exchange between arbitrary fermion lines, arbitrary finite multi-jet
amplitudes or incoming parton distribution counterterms. Separate
modules treat [electroweak corrections to light currents](SM-ew-current.md),
[the three-jet virtual amplitude](SM-three-jet.md) and
[initial-state subtraction](SM-initial.md).

## Regression and independent comparisons

~~~sh
cmake --build "$b" -j2 --target test_sm_open_line test_sm_transition \
    test_sm_real_transition test_sm_real_pair test_sm_gluon_loop \
    test_sm_gluon_box test_sm_gluon_scattering test_sm_dipoles hepcat-sm-loop
ctest --test-dir "$b" -R '^sm_(open_line|transition|real_pair|real_transition|gluon_loop|gluon_box|gluon_scattering|dipoles|qcd_example)$' --output-on-failure
~~~

The tests supply archived independent values. Each reference directory
contains generation and replay instructions. No reference value enters
the library or example constructor.

| Comparison | Rows | Observable |
|---|---:|---|
| [Neutral currents](../../tests/checks/open-madloop/) | 30 | Born and full virtual QCD interference |
| [Charged currents](../../tests/checks/weak-madloop/) | 18 | Born and full virtual QCD interference |
| [Real neutral](../../tests/checks/open-madloop/) and [charged](../../tests/checks/weak-madloop/) decays | 72 | Real tree square |
| [Z to a quark pair and a gluon](../../tests/checks/open-madloop/) | 9 | Both virtual poles, finite interference and cancellation against the integrated insertion |
| [Four gluons](../../tests/checks/gluon-madloop/) | 18 | Full color sum of the one-loop square at fixed helicity |

For the massive scalar width the regression independently evaluates
[Eqs. (2.13) to (2.15) of Djouadi](https://arxiv.org/pdf/hep-ph/0503172#page=77).
For charged decays it integrates the subtracted real spin sum directly
over energy and angle as a check on the analytic angular integral.
The W to top and bottom test deliberately lowers the top mass. Top
decay includes the physical test point. Neither test uses the narrow
width approximation for an intermediate resonance.
