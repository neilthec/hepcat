# Three-point exclusions at one loop

An open two-body decay, an endpoint and a closed channel require
different tests. Use [decay selection](SM-decay-selection.md) when a
real decay is open. Use the following spin and charge tests before
evaluating a product at exceptional kinematics.

~~~cpp
#include "sm_three_zero.hpp"
#include "model.hpp"
hepcat::model sm("models",1,"SM",4);
const auto x=hepcat::sm_loop::project_cubic(sm,{"A","Z","Z"});
if (x.zero) std::cout<<x.zero->mathematica()<<'\n';
~~~

The three particles are incoming. Omit massless helicity suffixes. The
spin lists use doubled projections, in the supplied order. The output
records the proper product count and the reason for the exclusion.
A disengaged optional means another calculation is required. Passing
an unproved family to the export function throws. A missing tree or an
empty collection of proper products never establishes the claim.

## Bose projection

* One adjoint and two color singlets cannot form a singlet.
* For three identical massless singlet vectors there are two equal
  helicities. On either three-point branch little-group covariance
  fixes the powers of the three brackets. The bracket of the equal
  pair has odd power and the other two powers are equal. Exchange of
  that pair reverses the sign. A gluon triple has additional color tensors.
* For two gluons and a photon, pair opposite charged orientations
  before integration. Each vector insertion is odd and the two color
  traces coincide. The implementation checks the paired cycles and
  both chiralities. This also covers opposite gluon helicities.
* With a vector and two identical neutral scalars only the difference
  of the two momenta remains after transverse projection. It is odd.
* For two identical massive neutral vectors and a positive photon set
  $p_1|3]=m x|3\rangle$. The three symmetric-spin products have the form
  $x^{1+k}\langle\mathbf{12}\rangle^{2-k}
  \langle\mathbf1 3\rangle^k\langle\mathbf2 3\rangle^k$, $k=0,1,2$.
  Exchange reverses $x$ and the first bracket. Every term has sign
  $(-1)^3$. For the other helicity interchange angle and square brackets.
* For three identical massive vectors write each state as a transverse
  spinor dyad $b_i$. In a two-component trace, paired products reduce
  to traces of two dyads. The even products reduce to a pair of
  states times the third state contracted with the momentum difference,
  or to three such differences. Both have an odd exchange. A single
  alternating four-dyad trace can contain all three states and one
  momentum, or two states and two momenta. Full symmetrization
  kills the former because the momentum cannot carry a totally
  antisymmetric combination of three labels. In the latter, exchange
  of the first two legs reverses both pairs in the trace and the
  remaining momentum difference changes sign. No physical product
  survives. Scalar coefficients are symmetric constants at the common
  three-point invariant. Off-shell neutral vertices need a separate test.

## Neutral charge

A massless chiral singlet under color has no opposite spin state for
a diagonal magnetic coupling. For each charged pair, inserting a soft
photon on the two sewn ends differentiates the two factors of the
same self energy. Shifting the integration variable in dimensional
regularization makes both derivatives external derivatives with
the same sign. Their coefficient is the sum of the two outgoing
charges, which is zero for a neutral external leg. This step requires
the complete charged-vector spin sum. Both masses in the loop must be
nonzero so the transverse coefficient is regular at the origin.

The implementation checks both placements, the absence of a photon
tree, charge conservation and minimal chirality. The neutral pole
condition removes mixing at zero transfer. An independent check uses
the [six proper contributions and mixing](../../tests/checks/threshold-zero-reference).
The separate terms can differ between calculations.

## Reproduce

~~~sh
b=tests/results/loop-build
cmake --build "$b" --target hepcat-sm-loop hepcat-loop-formulas test_sm_three_zero -j2
"$b/hepcat-loop-formulas" models sm projection.A.Z.Z mathematica
"$b/hepcat-sm-loop" models cubic-zeros --spinas tests/results/cubic-project
ctest --test-dir "$b" -R '^sm_three_zero' --output-on-failure
python3 -B tests/checks/threshold-zero-reference/threshold.py
python3 -B tests/checks/neutral-closed-zero-reference/project.py
~~~

Configure HEPCAT with SPINAS_ROOT for the compiled export test.
The example supplies 22 families, including 13 color controls. The
compiled client checks the family and spin numbers and can omit
all momentum operations. Test the [closed neutral projections](../../tests/checks/neutral-closed-zero-reference)
with complex momenta. There is no nondegenerate real MadLoop decay
comparison for the seven thresholds or the two closed channels.
