# Integrating the sewn products for a massive pair

The numerical backend evaluates two-, three- and four-point integrals
through second order in the loop momentum. Triangles also support third order. It receives invariants and
squared masses. HEPCAT handles the couplings, spin sums, counterterms
and external helicities separately.

Enable `HEPCAT_SM_PAIR` and set `COLLIER_ROOT` to an installation or
build directory containing `modules/collier.mod` and the library.
Use a compatible Fortran compiler. For a [binary128 build](QED-one-loop.md)
also enable `HEPCAT_COLLIER_QUAD`. Include `sm_pair_integrals.hpp`
and link the CMake target `hepcat_sm_pair`.

## Routing

Choose the integration variable so that the first denominator has
zero shift. Write the denominators as
\[
 d_i=(k+p_i)^2-m_i^2+i0,\qquad p_0=0,\qquad s_{ij}=(p_i-p_j)^2.
\]
In the first argument of `pair_integrals`, give the invariants in
cyclic order, followed by the two diagonals for a four-point integral.

| Denominators | Invariants |
| --- | --- |
| Two | $s_{01}$ |
| Three | $s_{01}, s_{12}, s_{20}$ |
| Four | $s_{01}, s_{12}, s_{23}, s_{30}, s_{02}, s_{13}$ |

The second argument gives the squared masses in denominator order,
starting at $m_0^2$. The third is the common **unsquared** scale in GeV.
For example, a photon and a Z can join a massless incident line and a
massive final line. In this example the external pair mass is 173 GeV,
the total energy is 500 GeV and the other diagonal is spacelike.

```cpp
using namespace hepcat::sm_loop;
constexpr long double s=500.L*500, m=173.L*173, z=91.188L*91.188L;
auto f=pair_integrals({0,0,m,m,s,-106000},{0,0,z,m},91.188L);
```

The finite part `f.scalar.finite` is approximately
$(-2.73236437+4.05436535i)\,10^{-10}$ in inverse fourth powers of GeV.
The double pole coefficient is $-1.52197892\,10^{-11}$ in the same units.
All outputs exclude the coupling product and $1/(16\pi^2)$.

## Using the coefficients

The scalar coefficient is `f.scalar`. To integrate a spinor chain
linear in $k$, substitute each $p_i$ in turn and weight the result
by `f.vector[i-1]`. The labels run from 1 through the last nonzero
shift. For two insertions use every ordered pair $p_i,p_j$ with
`f.tensor[i-1][j-1]`, followed by the metric contribution
`f.metric`. Both entries of a symmetric pair are stored. No additional
factor of two is needed when both are included.

For example, a contraction of the two insertions with one another
gives $D$ times the metric coefficient plus the sum of the tensor
coefficients weighted by $(s_{0i}+s_{0j}-s_{ij})/2$. Keep
$D=4-2\epsilon$ in this trace until the poles have been multiplied out.
Equivalently, one can cancel the first denominator using
$k^2=d_0+m_0^2$. The `sm_pair_integrals` test compares these reductions
and contracts each insertion separately against the shifts. It also
checks the [four-point scalar integrals](SM-four-integral.md) for
massless external particles.

Each coefficient has four complex components. Read `uv` for the
ultraviolet single pole, `double_pole` and `ir` for the infrared double
and single poles, and `finite` for the constant term. The common
$(4\pi)^\epsilon/\Gamma(1-\epsilon)$ is removed. The bridge uses
COLLIER's UV coefficient and varies the two independent IR constants.
The expansion of $\Gamma(1+\epsilon)\Gamma(1-\epsilon)$ adds
$\pi^2/6$ times the double pole to the finite result.
At zero momentum with both internal masses zero the bubble has
`uv=1` and `ir=-1`, so the sum of single poles vanishes.

The SM and QED interfaces serialize their COLLIER calls. The
coefficient evaluation restores the previous mode, scales and pole
constants before returning.


## Cubic triangle moments

Call `pair_integrals({w,w,s},{m2,n2,m2},mu,true)` for three
momentum insertions as in [W pair production](SM-ww-closed.md).
Use the same routing as at second order. `cubic[0]` through
`cubic[3]` give $C_{111}$, $C_{112}$, $C_{122}$ and $C_{222}$,
respectively. The index counts how often the second shift occurs.
Use each ordered triple once. The members `metric_vector[0]` and
`metric_vector[1]` give $C_{001}$ and $C_{002}$. For each, place the free
shift on each of the three insertions and contract the other two.
The default two-index calculation does not request these moments.
The regression contracts one insertion with the first shift and
uses $2k\cdot p_1=d_1-d_0+m_1^2-m_0^2-p_1^2$ to check the result
against rank-two triangles and translated bubbles.

## Imaginary part from two-particle phase space

For the invariant list $(a,a,b,b,s,t)$ and squared masses $(U,a,V,b)$,
take $U,V>0$, a physical scattering angle with $t<0$ and open external
pairs. When $\sqrt{s}>\sqrt U+\sqrt V$, only the opposite massive links
can produce an imaginary part. In `pair_integrals` we evaluate it
directly. This avoids the loss of precision seen when the two fermions
have very different masses. Other kinematics retain the ordinary
integral backend.

Set $A=(s-U-V)/2$ and $q^2=(A^2-UV)/s$. Combining the uncut denominators
with weights $x,1-x$ leaves an angular integral of the inverse square.
The angular average of its scalar part has denominator

$$
 \Delta=UV+4q^2\,[xa+(1-x)b-x(1-x)t].
$$

Thus $\operatorname{Im}D_0=2\pi q/\sqrt{s}\int_0^1 dx/\Delta$.
The two first angular moments give the vector and rank-two coefficients
in the same chord basis. We use a series when the weighted spatial
momentum tends to zero. Each half interval uses a logarithmic change of
variable at the outer endpoint. Independent quadrature orders must agree
before accepting the moments. Only the imaginary parts of the finite
coefficients change. Pole coefficients and real parts are untouched.
The [massive weak example](SM-pair-weak-box.md) includes a comparison
with binary128 reference integrals and MadLoop.

## Four massive spin sums

The largest supported symmetric tensor degree is eight. A cycle with
four longitudinal vector spin sums can require all eight entries.
Each metric pair counts twice. Both numerical entry points initialize
the same integral library with that limit, irrespective of call order.

For a check with equal masses squared $w$ and lightlike external legs,
the pole of the coefficient with four metric pairs is
\[
 \frac{1}{32}\int_{x_i\geq0}d^4x\,
 \delta(1-\sum x_i)(w-sx_0x_2-tx_1x_3)^2 .
\]
The regression integrates each simplex monomial exactly, on both sides
of the massive threshold. It also checks the eighth chord of a triangle
at small invariant, where the numerical recurrence would lose precision.

## Double poles and spin contractions

Include `sm_tensor_event.hpp` for evaluation of complete spin polynomials.
Call `event.evaluate_laurent(formula)` with an amplitude expression or
a prepared tensor. The four complex fields `uv`, `ir2`, `ir` and `finite`
keep the UV pole separate from the infrared poles. The same shift and
model bindings are accepted as for `evaluate`. The latter rejects a
surviving double pole. Multiplication by a polynomial in D retains terms
through second order in epsilon, as required by the double pole.
The integral backend already converts to the convention with
`(4 pi)^epsilon / Gamma(1-epsilon)` removed. Adding another finite
normalization shift would count it twice. Run the `sm_tensor_laurent`
CTest for an analytic check of the massless integrals and spin factors.

## Collinear four-point integrals

When three external particles are massless and the four internal
squared masses have the same positive value \(m^2\), a collinear
configuration need not make the integral singular. The momentum
basis used to solve for its coefficients can still become singular.
For ranks up to four, HEPCAT integrates the moments directly in
this region. This calculation uses a Fortran real kind with at least
32 decimal digits for the divided differences, independently of the
precision of the installed tensor provider.

Rotate the parameters so that \(h=s_{30}\) is the only possibly
nonzero external square. Put \(s=s_{02}\) and \(t=s_{13}\). The
polynomial in the integral is
\[
 \Delta=m^2-s x_0 x_2-t x_1 x_3-h x_0 x_3-i0,\qquad
 \sum_j x_j=1 .
\]
With \(g=0,1,2\) contracted pairs the finite weights are
\(1/\Delta^2,-1/(2\Delta),\log(\mu^2/\Delta)/4\), respectively.
Each occurrence of the \(j\)th shift supplies another \(-x_j\).
The last weight also contributes a UV coefficient \(1/24\)
after integration.

* Near \(t=0\), set \(x_0=u\). Divide the other three parameters by
  \(1-u\). At fixed \(u\), omitting the term \(-t x_1 x_3\) leaves
  an affine function on a triangle. Interchanging the chord labels
  treats \(s=0\) in the same way.
* Near \(s+t=h\), put \(x_0=u v,\ x_1=u(1-v),\
  x_2=(1-u)(1-w),\ x_3=(1-u)w\). The polynomial becomes
  \(m^2-u(1-u)(sv+tw)-(h-s-t)x_0 x_3-i0\).

The affine part can be integrated over the triangle or the square
using divided differences of primitives of the three weights.
Repeated nodes implement the powers of the parameters. Near
coincident nodes we use the convergent logarithm or inverse-power
series. For a displacement \(\delta=t\) or \(h-s-t\) with
\(|\delta|\leq 0.0003m^2\) we retain the correction by expanding
the weight through at most fourth order in \(\delta x_i x_j\).
The external momenta stay at their requested values. The remaining
integration pairs \(u\) and \(1-u\) and continues
\(u=v+i v(1-2v)\) on \(0<v<1/2\). Successive quadratures must
agree or the integral is reported as unresolved. Exactly on a
two-particle threshold we leave the physical cut to the ordinary
integral provider. Massless internal lines and higher ranks do
not use this expansion.

The regression integrates the original three-dimensional simplex
independently at spacelike and coincident momenta. It checks the
signs, the UV coefficient, nonzero displacements and the rotation of
the labels. The three-gluon example tests the continuation to a
physical channel.
