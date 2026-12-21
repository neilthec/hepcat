# Electroweak two-point amplitudes from spinor sewing

The C++ example prints the on-shell counterterms for one scalar doublet,
three diagonal fermion generations and massless neutrinos. From the
HEPCAT root run

~~~sh
b=tests/results/ew
cmake -S csource -B "$b" -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=ON
cmake --build "$b" -j2 --target hepcat-sm-loop test_sm_ew
"$b/hepcat-sm-loop" models ew
ctest --test-dir "$b" -R '^sm_ew' --output-on-failure
~~~

## Calculate an insertion

Include [sm_ew.hpp](../../csource/sm_ew.hpp) and link hepcat_sm_loop.
This example leaves out fermion cycles so you can inspect the charged
spin-one contribution to the photon slope.

~~~cpp
#include "model.hpp"
#include "sm_ew.hpp"
#include <iostream>
int main() {
    using namespace hepcat::sm_loop;
    hepcat::model sm("models", 1, "SM", 4);
    electroweak ew(sm);
    const auto& p = ew.inputs();
    auto photon = ew.self_energy(ew_channel::aa, 0, ew_sector::bosons);
    std::cout << photon.transverse.slope.finite << '\n';
    auto shifts = ew.on_shell();
    auto pole = ew.renormalized(ew_channel::ww, p.mw*p.mw);
    std::cout << shifts.mw2.finite << ' ' << pole.value.finite << '\n';
}
~~~

When sewing the insertion between two ends, use
`ew.vector_coefficients(ew_channel::zz, s)` to obtain `transverse`
and `dyad`. Both are `ew_term` values. For the momentum dyad $K$,
$s=\det K$, they obey $\Pi_\parallel=\Pi_T-sH$ with
$H$ given by `dyad`. The calculation collects the coefficient of the
two momentum insertions under the integral. This also works at zero
transfer without dividing by $s$. Choose `aa`, `az`, `zz` or `ww`,
and optionally supply a sector as in `self_energy`. For `aa` and
`az` the parallel part vanishes, so a photon denominator multiplying
the two-point insertion cancels before numerical evaluation.

With model 1 the bosonic photon slope is −0.00152192503. The complete
finite W mass-squared subtraction is about 91.7528 GeV².
Only the real part of the subtracted insertion vanishes at the pole.
Use the same input mass to form its square so a neighboring invariant
does not replace the regulated soft limit.

* Choose aa, az, zz, ww or hh. The invariant is momentum squared in
  GeV². A negative value is spacelike. The last argument selects
  bosons, fermions or full (default). The latter two include color.
* The returned transverse and parallel coefficients each give value
  and slope with respect to the invariant. The parallel coefficient
  equals minus the longitudinal coefficient in sm_vacuum.hpp. For hh
  read the scalar insertion from transverse. Renormalized values are
  supplied for the scalar and transverse parts only.
* Each term retains uv, ir and the complex finite part on the upper
  rim. Each pole multiplies $1/\epsilon-\gamma_E+\log(4\pi)$ with its
  own origin. A charged W at its pole has a soft residue. At a genuine
  massive branch point a singular slope raises an exception.
* one_point returns the one-point amplitude T. The tadpole entry in
  on_shell is its negative. The entries mw2, mz2 and mh2 are absolute
  squared-mass shifts. The field entries refer to the first field
  receiving half the indicated coefficient of the second. Other
  entries are fractional shifts. isospin_y refers to the hypercharge
  coupling. The quartic convention is $M_h^2=2\lambda v^2$ at tree level.

## What supplies the two ends?

The input is elementary constructive model 1, including the scalar
quartic. The tree collector checks the cubic spinor structures and
supplies the open pairings. First contract the two symmetric massive
spin indices and reduce the determinant on the pole. The continued
product acting on a two-by-two test matrix $u$ is

$$
u-P(P,u)/M^2,\qquad (a,b)=\tfrac12\operatorname{tr}(a\,\operatorname{adj} b).
$$

Sew two copies of the cyclic three-dyad product, including their local
crossed product. For a photon continue the open tree pairing between
the two ends unchanged. For a scalar close the unit product. Fermion
links supply the mass for like ends and the momentum for unlike ends.
This order retains terms that cancel just one denominator inside the
integral. The calculation keeps the regulated trace $D=4-2\epsilon$
for a closed spin-one identity and the radial angular average $1/D$.
Their finite contributions matter. The implementation reads no
target two-point functions or conventional diagram rules.

The off-shell choice for a nonconserved current, the regulator and the
subtractions are additional prescriptions. The four-dimensional spin
sums on a cut alone cannot fix them. The real poles, residues, mixing
zeros and electric charge fix the reported subtractions. At nonzero
charged masses the charge uses the Thomson limit. For each exactly
massless charged species the corresponding real vacuum polarization
at $M_Z^2$ replaces the singular zero-momentum subtraction. Calls with a model alone read masses and couplings
from that model. The scale defaults to its Z mass. To vary the scale,
start from `auto p = model_ew_inputs(sm);`, update `p.scale` and pass
`electroweak(sm,p)`. An explicit `ew_inputs{}` selects the separate
numerical test inputs in `sm_ew.hpp`. Both use zero widths and omit a
phenomenological fit to light-quark vacuum polarization.

## Independent checks and limitations

[The C++ test](../../tests/checks/sm-ew.cpp) compares values and slopes
to [independent Feynman diagrams](../../tests/checks/ew-reference/).
The massive products agree with the unitary-gauge representation for
these insertions. A second comparison uses the linear gauge in
[Denner, Appendix B](https://arxiv.org/abs/0709.1075).
The [MadLoop test](../../tests/checks/ew-madloop/) reads the UV model
library built by MG5. The charge and weak angle compare directly at
matched input masses. One-point and mass subtractions require the
vacuum shift. For field subtractions the test computes the difference
between the two independent diagram calculations. Regenerate the six
field differences with fields.py in the reference directory. This
conversion belongs strictly to validation. See also
[Denner and Dittmaier, Sec. 3](https://arxiv.org/abs/1912.06823)
and [Buttazzo et al., Appendix B](https://arxiv.org/abs/1307.3536)
for the tadpole convention and running couplings.

These tests compare counterterms, not full virtual scattering processes.
Isolated off-shell products can retain higher powers of the invariant
multiplying a UV pole. Their cancellation in general electroweak
amplitudes requires the other sewn contributions and remains to be tested.
