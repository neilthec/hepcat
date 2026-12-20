# Symbolic radial integration in C++

Include `loop_symbolic_integral.hpp` and link `hepcat_loop_sewing`.
`symbolic_moment` performs the angular contractions and the radial integral
on a polynomial in the entries of a two-component loop momentum. It
returns the coefficient of \(\Delta_{\rm UV}\) and the finite term as
exact expression IDs. The simplex integral remains explicit in each.

For example, an explicit factor of \(\epsilon\) in a two-link scalar
product removes the UV pole and leaves its coefficient as a finite
contribution.

```cpp
#include "amp_expression.hpp"
#include "loop_symbolic_integral.hpp"
#include <iostream>

int main() {
    using namespace hepcat;
    using namespace hepcat::loop_sewing::integral;
    Algebra a;
    const Id zero = a.integer(0), m2 = a.atom("m2");
    const std::array<Id,4> q{zero, zero, zero, zero};
    std::map<powers,Id> numerator;
    numerator[{0,0,0,0,0,1}] = a.integer(1);
    const auto r = symbolic_moment(a, numerator, {q,q}, {m2,m2}, a.atom("mu2"));
    std::cout << a.format(r.uv) << '\n'
              << amp_expression(a,r.finite,{"0","0"}).latex() << '\n';
}
```

This gives zero and the integral of one over the unit interval.

## Inputs and normalization

Use one expression arena for every input and the two results.
The six nonnegative powers refer to \(\ell_{00},\ell_{01},\ell_{10},
\ell_{11},t,\epsilon\), in that order. Here \(t^2\) is minus the squared
momentum in the orthogonal dimensions. Put the coefficients of the
\(\epsilon\) expansion in separate entries of the input map. For example,
\(D=4-2\epsilon\) contributes 4 and \(-2\) to consecutive powers.
The coefficients themselves must be independent of the integration
variables.

Give the entries of each shift \(q_i\) in the same order as the four
entries of \(\ell\). The denominators are
\((\ell+q_i)^2-m_i^2+i0\). Supply the squared masses and the squared
scale \(\mu^2\). The normalization matches `moment_integral`, including
division by \(i\pi^{D/2}\). Supply the coupling, statistics and any
overall loop factor separately.

The output for a nonzero term is `LoopSimplex[n,density]`. Write
\(x_i=\texttt{LoopX[i]}\), with \(x_i\ge0\) and \(\sum_i x_i=1\).
The measure is \(dx_1\cdots dx_{n-1}\) on this simplex. Mapping to a
unit cube requires the corresponding Jacobian. The uncontracted
powers of \(\ell\) are evaluated at \(-\sum_i x_i q_i\), with
\[
 F=\sum_i x_i m_i^2-\sum_{i<j}x_i x_j\det(q_i-q_j)-i0 .
\]

The angular sum uses
\((\partial_{00}\partial_{11}-\partial_{01}\partial_{10})^r/r!\).
For a term with \(r\) traces and \(t^{2j}\), let \(k=2+r+j-n\).
The radial factor before expanding is proportional to
\((-1)^{n+r}(-\epsilon)_j\Gamma(-k+\epsilon)F^{k-\epsilon}\).
For \(k\ge0\) the poles multiply both the explicit \(\epsilon\)
coefficient and the first term of \((-\epsilon)_j\). This keeps the
rational contributions even when the UV coefficient vanishes.
The remaining finite term of a pole contains
\(H_k-\log(F/\mu^2)\).

## Scope and checks

This projection assumes an IR-finite integral. It rejects manifest
scaleless bubbles and certain soft and collinear configurations.
Additional kinematic identities or numerical assignments can expose
other singularities. In those cases subtract the IR terms before
using this projection. Timelike cuts require the indicated continuation
of \(F\) when evaluating the symbolic integral. The implementation
accepts one through 64 links and total momentum rank up to 1024.

`tests/checks/loop-symbolic-integral.cpp` checks finite and UV terms
against analytic equal-mass moments, then compares complex translated
polynomials with the numerical recurrence in `moment_integral`.
The two evaluations use different quadrature rules and opposite orders
of assigning the simplex weights.
