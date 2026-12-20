# Real radiation from a flavor-changing current

`sm_real_transition.hpp` covers a massive vector current with two fermions
of unequal masses and a radiated massless vector. The spin sum uses the
[open pair construction](SM-real-pair.md) with $p^2=m^2$ and $r^2=M^2$
kept independent. For a current of invariant $s=(p+r+k)^2$ use
$x=2(p,k)$ and $y=2(r,k)$, with $k^2=0$.

```cpp
#include "sm_real_transition.hpp"
using namespace hepcat::sm_loop;
auto exact = symbolic_real_transition();
auto latex = exact.vector.latex();
auto wolfram = exact.axial.mathematica();
auto born = real_transition_born(s, m, M);
auto real = real_transition(s, m, M, x, y);
auto regular = real_transition_remainder(s, m, M, x, y);
```

The formula uses `LoopS`, `m`, `M`, `s13` and `s23` for $s,m,M,x,y$.
Here `s13` and `s23` are twice the momentum products, with the
corresponding mass squares removed. Spin sums here are unaveraged.
In particular when $m=M$ the vector and axial weights are three times
the corresponding weights in `real_pair`.

## Constructing the weights

In `sm_real_trace.hpp` the two mass insertions contribute $m M$. All
other mass dependence follows from reducing products of the momentum
dyads with $2(p,r)=s-m^2-M^2-x-y$. HEPCAT checks the Ward identity
before specifying the masses or a particular kinematic region. The
two spin projections differ in the sign of the mass insertion.
Let $\eta=+1$ for the vector and $\eta=-1$ for the axial coupling.
The two-body spin weight is

$$
B_\eta=2 [s-(m-\eta M)^2]\left[2+\frac{(m+\eta M)^2}{s}\right].
$$

The real spin weight reduces to

$$
R_\eta=4B_\eta\frac{xy(s-m^2-M^2-x-y)-m^2y^2-M^2x^2}{(xy)^2}
 +\frac{8(x^2+y^2)+4(m-\eta M)^2(x+y)^2/s}{xy}.
$$

The code extracts the first term from the exact spin sum and verifies
that the remaining numerator is divisible by $xy$ over the original
common denominator $(xy)^2$. It solves for the symmetric quadratic
coefficients in the second term. `real_transition_remainder` evaluates
the second term directly.

For the integral over $-1\le z\le1$ with a chosen angular map $x(z),y(z)$,
supply $T=\int dz\,(x+y)^2/(xy)$ to
`angular_transition_remainder(s,m,M,T)`. This returns the angular integral
of the second term using $\int dz\,(x^2+y^2)/(xy)=T-4$. Include the
phase-space weights and the integral of the first term separately.

## Crossing and colors

For $W^+\to t\bar b g$ use $s=M_W^2$, $m=m_b$, $M=m_t$, $x>0$, $y>0$.
The quark masses have to allow this decay. For $t\to b W^+g$ use
$p=p_b$, $r=-p_t$ and outgoing $k$, so $x>0$ and $y<0$. The crossing
of the fermion introduces an overall minus sign in the spin sum.
The code keeps the signed result so the caller can apply the correct
initial average.

For the two channels respectively, multiply
$|g_V|^2 R_+ + |g_A|^2 R_-$ by

$$
\frac{N_c}{3}\,C_F\,4\pi\alpha_s,\qquad
-\frac12\,C_F\,4\pi\alpha_s.
$$

Here $g_V=(g_L+g_R)/2$ and $g_A=(g_L-g_R)/2$. The initial quark color
average in the second formula cancels the final color sum.
The code accepts signed nonzero $x,y$ for analytic crossing. For a
decay rate the supplied momenta must belong to the physical decay region.

## Checks

`tests/checks/sm-real-transition.cpp` takes the models directory and
`tests/checks/weak-madloop/real.csv`. It checks the two-body spin weights
against the open-line projection and the real radiation against the
independent MadGraph matrix elements. The scan includes 27 points for
each decay. The W channel uses reduced top masses to open its phase
space. Additional checks cover the soft limit, exchange of the two
fermions, equal masses, the angular integral and exact zero denominators.
