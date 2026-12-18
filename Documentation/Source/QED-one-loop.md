# Massive QED at one loop in C++

Use `hepcat::qed_loop::two_point` for the electron self-energy and the transverse
photon vacuum polarization of **one massive charged species**. The class uses
two-component angle and square spinors in physical 3+1 dimensions. It accepts a
real invariant and returns complex coefficients, including the upper boundary
values above the production thresholds.

## Run the comparison

From the HEPCAT root, using the [native build prerequisites](../../csource/README.md),

```sh
cmake -S csource -B tests/results/loop-build -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=ON
cmake --build tests/results/loop-build --target hepcat-qed-loop test_qed_loop -j2
tests/results/loop-build/hepcat-qed-loop models
ctest --test-dir tests/results/loop-build -R '^qed_loop$' --output-on-failure
```

The [example](../../tests/QED-1-loop.cpp) sets the overall loop factor
`e²/(16π²)` to one to display the coefficients. Use the actual charge for a
physical calculation. The two input models are the constructive QED vertices
and the four-point part of the QED amplitude table. No higher-point tree or
external reference model is needed.

## Evaluate a point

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

## What the methods compute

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

## Read the result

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

The code is specific to the two stated one-loop functions. It does not
construct arbitrary one-loop amplitudes. It uses `long double`, whose
precision depends on the platform. Extremely small mass ratios can make
a threshold numerically indistinguishable from the pole. Invalid inputs,
unresolved quadrature and unsupported structures raise exceptions. The
[regressions](../../csource/qed_loop_tests.cpp) include analytic special
values, independent scalar integration benchmarks, both sides of thresholds,
changes of units, scale dependence and a deliberately altered model row.
