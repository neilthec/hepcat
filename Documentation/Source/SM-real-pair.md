# Real radiation from an equal-mass fermion pair

`sm_real_pair.hpp` gives the real emission needed together with the
one-loop correction to a neutral current. It uses outgoing momenta $p,r$
for the fermions and $k$ for the massless emitted particle. Define

$$
s=(p+r+k)^2,\qquad x=s_{13}=2(p,k),\qquad y=s_{23}=2(r,k).
$$

In this interface $s_{13}$ and $s_{23}$ exclude the fermion mass squared.
The parent spin is averaged, the final spins are summed and the model
couplings and colors are stripped.

```cpp
#include "sm_real_pair.hpp"
using namespace hepcat::sm_loop;
auto exact = symbolic_real_pair();
auto expression = exact.vector.latex();
auto wolfram = exact.axial.mathematica();
auto real = real_pair(s, mass, s13, s23);
auto hard = real_pair_remainder(s, mass, s13, s23);
```

For gluon emission from a color singlet multiply the result by
$N_c C_F 4\pi\alpha_s$. Use the scalar weight with the squared scalar
coupling. For the vector current, combine the vector and axial weights
with $|(g_L+g_R)/2|^2$ and $|(g_L-g_R)/2|^2$, respectively. The mixed
parity term vanishes in this unpolarized decay. A polarized source would
need additional spin information.

## Sewing and reduction

Open the two ends of the current $J$ with the emitted polarization dyad
$b$. Between the two external spinors the emission takes the form

$$
\frac{[2(p,b)+b\,k]J}{x}
-\frac{J[2(r,b)+k\,b]}{y}.
$$

Adjacent dyads alternate with their adjugates, starting with the
chirality of the external spinor. $J$ is the identity for a scalar
and the parent polarization dyad for a vector. The axial coupling
reverses the relative sign of the two chiralities.

When closing the spin sums, opposite brackets insert the momentum.
Equal brackets insert the mass. The two mass factors multiply the
reversed chain with sign $-1$ for scalar and vector and $+1$ for axial
couplings. The parity-even traces reduce by successively applying
$X\,\mathrm{adj}(Y)+Y\,\mathrm{adj}(X)=2(X,Y)\,\mathbf 1$.
The code substitutes $b=k$ in a separate calculation and requires every
monomial of the resulting Ward identity to vanish.

Write $B$ for the corresponding two-body weight. The same contraction
without radiation gives

$$
B_S=2(s-4m^2),\qquad B_V=\frac43(s+2m^2),\qquad
B_A=\frac43(s-4m^2).
$$

From the real numerator over $x^2y^2$ subtract
$4 B [xy(s-x-y)-m^2(x+y)^2]$. The algorithm checks exact divisibility
of the remainder by $xy$ and collects the symmetric quadratic terms.
This gives

$$
R=4 B\frac{xy(s-x-y)-m^2(x+y)^2}{x^2y^2}
+\frac{F}{xy},
$$

$$
F_S=4(x+y)^2,\quad
F_V=\frac83(x^2+y^2),\quad
F_A=\frac83\left[x^2+y^2+\frac{2m^2}{s}(x+y)^2\right].
$$

`real_pair_remainder` evaluates $F/(xy)$ directly. It avoids subtracting
large terms near the soft limit. For positive mass this term is finite
as $k$ becomes soft. At zero mass, collinear singularities still require
subtraction. See [massless dipoles](SM-dipoles.md).

For a pair of velocity $v$ in its own rest frame,
$x:y=(1-vz):(1+vz)$ with $z$ the cosine of the emission angle.
`angular_remainder(s, mass, v)` integrates the reduced expression
over $-1\le z\le 1$ directly. It uses
$\int dz\,(x+y)^2/(xy)=8\,\mathrm{atanh}(v)/v$ and
$\int dz\,(x^2+y^2)/(xy)=8\,\mathrm{atanh}(v)/v-4$.
These expressions have finite limits at $v=0$. The endpoint $v=1$
requires massless collinear subtraction.

## Reproduction

`tests/checks/sm-real-pair.cpp` takes the models directory and
`tests/checks/open-madloop/real.csv`. It reads the one-loop open-line
couplings from the elementary model and checks the absolute real
matrix elements against independent MadGraph tree results for
$h,Z\to b\bar b g$. Each channel samples three masses and three
points per mass. Separate checks cover the massless and massive soft
limits, the finite remainder, exchange symmetry, rescaling and invalid
kinematics. MadLoop tests of the virtual corrections are separate.
