# Massive QED at one loop in C++

Use `hepcat::qed_loop::one_loop` for a renormalized one-loop amplitude
with arbitrary numbers of electron-positron pairs and photons. Use
`hepcat::qed_loop::two_point` for the electron self-energy and the transverse
photon vacuum polarization of **one massive charged species**. The class uses
two-component angle and square spinors in physical 3+1 dimensions. It accepts a
real invariant and returns complex coefficients, including the upper boundary
values above the production thresholds.

## Run the comparison

From the HEPCAT root, using the [native build prerequisites](../../csource/README.md),

```sh
cmake -S csource -B tests/results/loop-build -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=ON
cmake --build tests/results/loop-build -j2 --target hepcat-qed-loop test_qed_loop \
  test_qed_loop_plan test_qed_loop_charged test_qed_loop_light test_qed_loop_higher
tests/results/loop-build/hepcat-qed-loop models
ctest --test-dir tests/results/loop-build -R '^qed_loop' --output-on-failure
```

The [example](../../tests/QED-1-loop.cpp) sets the overall loop factor
`e²/(16π²)` to one in the two-point comparison. Its general examples use `e = 1`. Use the actual charge for a
physical calculation. The two input models are the constructive QED vertices
and the four-point part of the QED amplitude table. No higher-point tree or
external reference model is needed.

## Evaluate a scattering amplitude

Include [qed_loop_amplitude.hpp](../../csource/qed_loop_amplitude.hpp) and link
to the CMake target `hepcat_qed_loop`. This complete example computes the
one-loop Compton contribution, with both electrons spin up. It uses the same
test parameters as the four-point checks, in units of the electron mass.

```cpp
#include "qed_loop_amplitude.hpp"
#include <cmath>
#include <iostream>

int main() {
    using namespace hepcat::qed_loop;
    const hepcat::model v("models", 3, "QED", 3);
    const hepcat::model t("models", 4, "QED", 4);
    const one_loop loop(v, t, {1, 1, 0.5L, 8, 1});
    const real c = 1 / std::sqrt(2.L);
    const value I(0, 1);
    const auto amp = loop.prepare({
        electron_state({1,0,0,0}, 1, 0),
        electron_state({1.05L,-.2L,0,.25L}, 1, 0, true),
        {leg::photon, {.25L,0,0,.25L}, {0,c,I*c,0}},
        {leg::photon, {-.2L,-.2L,0,0}, {0,0,-I*c,-c}}
    });
    auto result = amp.refine(16, 22, 1.e-9L, 1.e-9L);
    if (!result.converged) return 1;
    std::cout << amp.cycles() << " cycles, amplitude "
              << result.amplitude << '\n';
}
```

There are eight cycles. Multiplying the result by `16*pi*pi` gives
approximately `0.2085045451`. The amplitude includes the charge powers
and loop normalization. It is a complex virtual correction with the
external legs amputated. To obtain a cross-section correction one also
needs interference with the tree, spin sums or averages, and infrared
cancellation with the corresponding real radiation.

### Specify external states

All momenta enter in the order energy, x, y, z. The metric is (+,-,-,-).
Give `electron_state` the physical momentum, mass, spin index 0 or 1
and optionally `true` for an outgoing electron. The helper constructs
the two rest-chart spinors and handles crossing. For a photon use
`helicity_photon(angle, square, helicity, reference)`. The reference is
an angle spinor for +1 or a square spinor for -1. Angle brackets use
the determinant and square brackets its negative. For an outgoing
photon cross the momentum, helicity and spinors consistently.

One can also set `external` directly. The fields are the particle type,
incoming momentum, photon polarization, and the pair of angle and
square spinors. Supply a column for `leg::electron` or a dual row for
`leg::positron`. In particular an outgoing physical electron uses the
latter type and negative incoming momentum. The dual row is contracted
as supplied, without a second complex conjugation. Choose a component
by setting one entry to one and all others to zero. This is useful for
a proper function with an off-shell probe. The fermion sign refers to
matching the ordered sources with the ordered sinks.

### What is automatic

* The [cycle planner](../../csource/qed_loop_plan.hpp) partitions the
  labeled external legs into rooted trees. Charge fixes the allowable
  joins. It removes rotations, duplicate traversals, external self-energies
  and closed charged loops with an odd number of photon attachments.
* The code sums the rooted trees by subsets with the fermionic exchange
  signs. It performs the internal spin sums before continuing a mass or
  momentum link away from its pole. It expands the numerator only in the
  four loop momentum components. Repeated contracted derivatives supply
  all the angular moments.
* The electron and photon two-point subtractions, the vertex counterterm
  fixed by the electron field residue, and the gauge-invariant sum of
  four-photon orders exhaust the UV cases. The last uses subtraction
  at zero external momenta with fixed photon probes. This retains the
  finite local contribution. The remaining cycles use convergent integrals.
* The returned proper or scattering functions use on-shell subtraction.
  Spin algebra stays four-dimensional, and the divergent terms use
  dimensional reduction with its finite terms. The virtual photons on
  the cycle have positive infrared mass. Hard tree exchanges remain
  massless. Singular hard exchanges require a separate pole limit.

### Choose the integration method

* `loop.evaluate(legs, order, deformation)` integrates a cycle at a time
  and caches common branches. `loop.visit(legs, callback)` exposes each
  cycle and its individual prepared integral. Sum all contributions before
  interpreting cancellations. Individual terms need not be gauge invariant.
* `loop.prepare(legs)` retains every numerator polynomial. Use
  `amp.evaluate(order, deformation)` for fixed tensor-product Gauss
  quadrature, or `amp.refine(first, last, abs_tol, rel_tol, deformation)`
  to compare successive orders. The latter stops at the first acceptable
  change or returns `converged=false` at the last order. The tolerances
  apply to the full amplitude. Order agreement is a diagnostic, not an
  error bound. If there is a unique very light link, Gauss quadrature
  concentrates nodes near its corner of the simplex.
* `amp.sample(cube, deformation)` supplies the summed integrand with
  the Jacobians included for use with a separate integration routine.
  Use `amp.dimension()` open-unit-interval coordinates. Assign each
  parameter a fraction of the remaining weight and the last parameter
  the remainder. Shorter cycles ignore unused variables. Two-point
  insertions are integrated analytically or by the two-point quadrature
  and are constant in this cube. `loop.sample(legs, cube, deformation)`
  also works without retaining all polynomials.
* The default displacement is zero. For real invariants above a physical
  cut use a positive contour displacement and check both it and the order.
  The [four-electron test](../../csource/qed_loop_charged_tests.cpp) at
  `s/m² = 7` uses orders 52 and 64 with displacements 3.5 and 3.8.
  A displacement multiplies the simplex gradient divided by the largest
  squared mass or absolute pair invariant on that cycle. It selects
  the negative imaginary part of the denominator.

The algorithm has no list of allowed external processes. The bit mask
supports up to 64 labels. Factorial growth and the number of quadrature
variables limit feasible runs much earlier. The code assumes one massive
charged species, a minimal local current and a covariant photon contraction.
It handles real pair invariants and analytic tests with complex momenta.
Bubble invariants must be real. Complex pair invariants in higher integrals
require a positive real denominator on the integration region. Pinches,
singular forward limits and arbitrary complex sheets can require additional
analysis. An unconverged integral cannot be counted as a validation.

The standard tests include independent cycle counts through six legs, signed
amplitudes through four, Ward and exchange checks at five, and a six-photon
integrand comparison. To also run the slower integrated six-photon example,
use `tests/results/loop-build/test_qed_loop_light models --integrate`.

## Evaluate a two-point function

Include [qed_loop.hpp](../../csource/qed_loop.hpp) and link your target to
`hepcat_qed_loop`. This example uses the electron mass as its unit.

```cpp
#include "qed_loop.hpp"
#include <cmath>
#include <iostream>

int main() {
    using namespace hepcat::qed_loop;
    const hepcat::model vertices("models", 3, "QED", 3);
    const hepcat::model trees("models", 4, "QED", 4);
    const real m = 1, alpha = 1.L / 137;
    const real e = std::sqrt(4 * std::acos(-1.L) * alpha);
    const two_point loop(vertices, trees, {m, e, m/100, 100*m, m});
    const real s = 5 * m * m;
    const auto a = loop.evaluate(s, method::sewing);
    const auto b = loop.evaluate(s, method::dispersion);
    const auto c = loop.evaluate(s, method::sewing, spin_scheme::conventional);
    std::cout << a.dimensional.on_shell.Pi << '\n'
              << b.dimensional.on_shell.Pi << '\n'
              << c.dimensional.on_shell.Pi << '\n';
}
```

The inputs in order are the positive electron mass, real nonzero charge,
positive photon infrared mass, heavy Pauli-Villars mass and positive
dimensional regularization scale. Use one system of units and a heavy mass
larger than either light mass. Keep the photon mass positive through the
pole derivative. The electron field normalization has a soft logarithm.
The invariant `s` is the signed momentum squared, in mass units squared.

### What the two-point methods compute

* `method::sewing` checks the two three-point helicities and closes the spinor
  ends of the minimal charged links. Equal ends give the mass and unlike ends
  give the momentum insertion. The free inverse relation continues these
  links away from the pole. Quadrature of scalar parameter integrals is
  split at the real roots of each denominator.
* `method::dispersion` separates the two exchange channels in the four-fermion
  row, including the relative exchange sign. It computes two-body spin sums
  and evaluates the subtracted dispersion integrals. The leading spectral
  density fixes the UV pole. The continued phase space and transverse
  angular average supply the local finite terms. `loop.cut(s)` returns the
  imaginary parts divided by π before the heavy subtractions.
* Both routes assume the minimal local interaction and the covariant
  photon contraction in Feynman gauge. Off-shell electron coefficients are
  gauge dependent. A physical helicity sum on a forward tree alone cannot
  supply this choice or the local subtraction. The input reader checks the
  supported QED spinor structures and the agreement of their couplings. It
  rejects unrecognized forms, including possible algebraic rearrangements.

### Read the two-point result

Each `coefficients` contains `A`, `B` and `Pi`, including the coupling factor.
The electron insertion has momentum coefficient `A` and mass coefficient
`B`. The photon correction relative to tree-level exchange is `-Pi`.
The on-shell subtraction fixes the pole mass, unit electron residue and
`Pi_R(0) = 0`. The subtracted functions are evaluated at the requested
invariant, which may be off shell.

* `dimensional.pole` multiplies `1/ε - EulerGamma + log(4π)`. Add
  `dimensional.finite` for the bare coefficient through order ε⁰.
  `dimensional.on_shell` holds the renormalized values. The corresponding
  mass shifts and field counterterms have `_pole` and `_finite` suffixes.
  The conventions are `m0 = m - mass_shift` and `Zi = 1 + deltai`.
* Both spin choices continue the loop measure to `D = 4 - 2ε`. The default
  `spin_scheme::dimensional_reduction` keeps the spin count at four.
  `spin_scheme::conventional` applies the finite one-loop conversion to
  conventional dimensional regularization. At fixed positive infrared
  mass the changes in `(A, B, Pi)` are `(1, -2, 0) e²/(16π²)` before
  subtraction. The corresponding counterterms remove the changes.
* `regulated` and `pv_subtracted` use finite Pauli-Villars masses, before
  and after subtraction. The unsuffixed `mass_shift`, `delta2` and `delta3`
  also use these masses. The top-level `on_shell` takes the heavy-mass
  limit analytically. Compare `pv_subtracted` at increasing masses to test
  that limit.

The two-point comparison uses `long double`, whose
precision depends on the platform. Extremely small mass ratios can make
a threshold numerically indistinguishable from the pole. Invalid inputs,
unresolved quadrature and unsupported structures raise exceptions. The
[regressions](../../csource/qed_loop_tests.cpp) include analytic special
values, independent scalar integration benchmarks, both sides of thresholds,
changes of units, scale dependence and a deliberately altered model row.
