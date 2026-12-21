# Finite scalar triangle with three independent masses

Include `sm_triangle.hpp` and link `hepcat_sm_loop`. The six arguments
of `finite_triangle(p2,s,q2,u,v,w)` are all **squared** quantities.
The shifts on the three links are \(0,-p,-q\), in that order, and
\(s=(p-q)^2\). The symbolic integral has the same argument order,
`LoopC0[p2,s,q2,u,v,w]`. For instance, a charged partner can have
a different mass from the external fermion.

```cpp
using hepcat::sm_loop::finite_triangle;
const long double b = 4.7L*4.7L, z = 91.188L*91.188L;
const long double t = 173.L*173.L, w = 80.419L*80.419L;
auto two_tops = finite_triangle(b,z,b,w,t,t);
auto two_Ws   = finite_triangle(b,z,b,t,w,w);
auto two_bs   = finite_triangle(b,z,b,z,b,b);
```

For inputs in GeV squared the first two results are real,
\(-2.52517394\,10^{-5}\) and \(-4.51523584\,10^{-5}\)
in inverse GeV squared. The last is
\((-1.03250965-2.61257658i)\,10^{-4}\). The two lighter
fermions can both be on shell at the chosen current mass.

## Measure and boundary value

For \(a+b+c=1\) set
\[
 \Delta=au+bv+cw-abp^2-bcs-caq^2.
\]
The result is \(-\int_{a,b,c\ge0} da\,db\,dc\,
\delta(1-a-b-c)/(\Delta-i0)\). No coupling or factor of
\(1/(16\pi^2)\) is included.

To integrate in one variable, write the simplex coordinates in the ratios
\((t,X,1-X)\) and \((1,t X,t(1-X))\). Each chart uses \(0<t,X<1\).
Multiplying \(\Delta\) by \((1+t)^2\) gives a quadratic in \(X\),
\[
 F(X)=C(1-X)+E X-sh^2 X(1-X),\qquad h=1\ \text{or}\ t.
\]
The remaining weight before the overall minus sign is \(h/(1+t)\).
Let \(M=C+E-sh^2\), \(K^2=M^2-4CE\). For \(K^2>0\)
the integral in \(X\) is
\[
 \frac1K\left(\log\left|\frac{M+K}{M-K}\right|
                    +i\pi N\right),
\]
where \(K>0\) and \(N\) counts the zeros of \(F\) inside the
unit interval. The negative discriminant gives a real arctangent.
The second chart uses \(K/h\) so the explicit weight cancels its
factor of \(h\).

The outer integral splits where either endpoint value or the
discriminant vanishes. This exposes the threshold before sampling.
A sixth power change of variable at the ends of each piece smooths
the logarithms and inverse square roots. The implementation compares
successively refined quadratures. A failed refinement is an error.
The calculation uses the platform `long double` precision. It requires
real nonnegative internal mass squares. It rejects soft and collinear
singularities that require a Laurent expansion. Use the corresponding
current routine for the complete virtual amplitude. A singular Landau
point or an unresolved near pinch may also raise an exception.

## Moments in the same variables

The function `finite_triangle_moments(p2,s,q2,u,v,w)` returns the
six integrals with weights \(1,b,c,b^2,bc,c^2\), in that order.
For the shifts \(0,-p,-q\), the terms proportional to \(p\) and
\(q\) carry the weights \(b\) and \(c\). The symbolic `LoopPairC`
coefficients multiply the actual shifts. Thus `LoopPairC[1,0,...]`
is minus the integral with weight \(b\), while `LoopPairC[1,2,...]`
is the integral with weight \(bc\). The inner integration keeps each
weight through the endpoint logarithms, including the imaginary parts
on a cut. The outer quadrature tests convergence of all six integrals.

When a massless link and both adjacent massive links can be on shell
at the soft endpoint, call
`soft_triangle_moments(p2,s,q2,u,v,w,mu)` with the unsquared scale.
Its first array contains the single infrared pole coefficients and
its second the finite parts. For a massless first link, \(u=0\),
\(v=p^2\), \(w=q^2\), set \(b=r(1-z)\), \(c=rz\). Then
\[
 \Delta=r^2[(1-z)v+zw-z(1-z)s].
\]
Each factor of \(b\) or \(c\) removes the divergence at \(r=0\).
For the other soft corners the same argument applies after permuting
the three weights. This prescription requires both adjacent masses to
be nonzero.

## Checks

[The regression](../../tests/checks/sm-triangle.cpp) checks the analytic
equal-mass threshold and its two sides, a massless internal line,
rescaling, direct two-dimensional integration below threshold, permutations
of the links and independent values of the scalar function. It uses
\(C_0(0,0,0,m^2,m^2,m^2)=-1/(2m^2)\) from the area of the simplex
for the degenerate point. The version of OneLOop used in the comparison
returned zero there, so that point has a separate analytic check.

The numerical references for nondegenerate kinematics were generated
with [A. van Hameren's OneLOop](https://arxiv.org/abs/1007.4716),
version 3.4 bundled in MadGraph. The following Fortran example runs
in a scratch directory with the original
`vendor/IREGI/src/oneloop/avh_olo_foriregi.f90`. It takes real squared
invariants and masses, returns the complex finite coefficient and
also reports the two poles. Both poles must vanish for this comparison.

```fortran
program triangle_reference
  use avh_olo_foriregi
  implicit none
  real(8) p2,s,q2,u,v,w
  complex(8) result(0:2)
  read(*,*) p2,s,q2,u,v,w
  call olo_c0(result,p2,s,q2,u,v,w)
  print *,result
end program
```

The library and the C++ regression do not link to OneLOop.
