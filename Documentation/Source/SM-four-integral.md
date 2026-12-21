# Scalar four-point integrals with massless external particles

Include `sm_four_integral.hpp` and link `hepcat_sm_loop`. The two
arguments `s` and `t` are the invariants between opposite links 1 and 3
and between 2 and 4. All external mass squares are zero. The internal
masses are supplied **squared**. Both invariants can be spacelike.
At most one can be timelike. In the timelike region the integrals
retain the complex boundary value.

```cpp
using namespace hepcat::sm_loop;
const long double w=80.419L*80.419L, z=91.188L*91.188L, top=173.L*173.L;
const long double s=40000, t=-25000, mu=91.188L;
auto neutral = finite_massless_box(s,t,z,z);        // z,0,z,0
auto charged = finite_massless_box(s,t,w,w,top);    // w,0,w,top
auto mixed = soft_massless_box(s,t,z,mu);           // 0,0,z,0
auto light = soft_massless_box(s,t,0,mu);           // 0,0,0,0
```

The values have mass dimension \(-4\) and exclude couplings and
\(1/(16\pi^2)\). In these examples `neutral` is
\((1.52346468+1.35126175i)10^{-8}\) and `charged` is
\((3.32075037+4.91233258i)10^{-9}\) in \({\rm GeV}^{-4}\).
For the last two integrals the three complex entries, in order, are
the double pole, single pole and finite coefficient. The scale `mu`
is **unsquared**.

## Finite integral

Let the four simplex variables be \(x_i\) and the squared internal
masses be \(u,0,v,b\). For \(u,v>0\), \(b\ge0\), the integral is
\[
 \int_{x_i\ge0}\frac{\delta(1-\sum x_i)\prod_i dx_i}
 {(ux_1+vx_3+bx_4-sx_1x_3-tx_2x_4-i0)^2}.
\]
In homogeneous coordinates set \(x_1+x_3=1\) and use the ratios
\((1-x,y,x,z)\). With \(m=(1-x)u+xv,\ Q=m-sx(1-x)\),
the denominator before squaring becomes
\[
 (m+(b-t)z)y+Q+(m+b)z+bz^2 .
\]
Integrating \(y\) from zero to infinity leaves the reciprocal of the
product of the two coefficients. For \(b=0\) the \(z\) integral gives
\[
 D_0=\int_0^1 dx\,
 \frac{\log(m^2)-\log(-t-i0)-\log(Q-i0)}{m^2+tQ}.
\]
The integrand has a removable limit \(1/m^2\) at \(m^2+tQ=0\).
For \(b>0\) write the quadratic as \(b(z+z_1)(z+z_2)\) and use
\[
 \int_0^1 dx\,\frac{J(z_1)-J(z_2)}{b(z_2-z_1)},\qquad
 J(r)=\frac{\log[(b-t-i0)/m]+\log r}{(b-t)r-m}.
\]
The code takes the analytic limits at coincident roots and at \(t=b\).
It resolves each zero of \(Q\) before quadrature, retaining the distance
from that zero even at nodes closer than a floating-point spacing.
Successively refined integrals must agree. The singular point \(b=t=0\)
is excluded.

## Dimensional continuation

Use \(D=4-2\epsilon\), strip \((4\pi)^\epsilon/\Gamma(1-\epsilon)\),
and let \(s,t\) carry \(+i0\). For \(v>0\) the squared masses are
\(0,0,v,0\). Rotating the parameters by two places makes the first
massive. On the unit simplex, put \(x_1=wa,\ x_2=w(1-a)\). Integrate
\(x_3\) and use \(x_4=1-w-x_3\). The result is
\[
 \Gamma(1+\epsilon)\Gamma(1-\epsilon)\mu^{2\epsilon}
 \int_0^1 dw\, w^{-1-\epsilon}\int_0^1 da\,
 \frac{(aA)^{-1-\epsilon}-[B+(v-B)a]^{-1-\epsilon}}{(s+t)a-t},
 \quad A=v-s(1-w),\quad B=-t(1-w).
\]
Here the \(a\) integral is
\[
 \frac{1}{-tA}\left[
 -\frac{(AB/v)^{-\epsilon}}{\epsilon}
 +\epsilon\left(\frac{\pi^2}{6}-{\rm Li}_2(1-B/v)
                        -{\rm Li}_2(1-A/v)\right)
 +O(\epsilon^2)\right].
\]
This follows by changing variables to \(va/[B+(v-B)a]\) and
integrating the singular power at zero separately. The term of order
\(\epsilon\) multiplies a pole at \(w=0\). Keeping it and the two
Gamma functions gives
\[
 \begin{split}
 L &= \log\frac{\mu^2}{-t}-2\log(1-s/v),\\
 D_0 &=\frac{1}{t(s-v)}\left[
 \frac{1}{\epsilon^2}+\frac{L}{\epsilon}
 +\frac{L^2}{2}+4{\rm Li}_2(s/v)+{\rm Li}_2(1+t/v)-\frac{\pi^2}{6}
 \right]+O(\epsilon).
 \end{split}
\]

For \(v=0\) the additional collinear regions change the pole structure.
Expanding [Ellis and Zanderighi, Eq. (4.18)](https://arxiv.org/pdf/0712.1851#page=16)
in the same normalization gives
\[
 D_0=\frac{1}{st}\left[\frac{4}{\epsilon^2}
 +\frac{2(L_s+L_t)}{\epsilon}+2L_s L_t-\pi^2\right]+O(\epsilon),
 \qquad L_r=\log\frac{\mu^2}{-r-i0}.
\]
The Laurent routine rejects \(s=v\) or \(t=0\).

## Independent checks

[The regression](../../tests/checks/sm-four-integral.cpp) checks
25 finite inputs, 10 one-mass Laurent expansions and six completely
massless expansions against [OneLOop](https://arxiv.org/abs/1007.4716).
Other checks include the continuation across the two cuts, homogeneity,
scale dependence, coincidences, exchange of opposite links and
independent quadrature. In the equal-mass examples with \(u=v=1\)
the reference library gave unstable values at some special kinematics,
including \(s=2,t=-2\) and \(s=-2,t=-1/2\). The regression evaluates
the integral in \(x,z\) directly there. At \(s=4\) the exact square
\(Q=(2x-1)^2\) also allows doing the \(x\) integral first.

To reproduce the independent entries, compile the following driver
with `vendor/IREGI/src/oneloop/avh_olo_foriregi.f90` in MadGraph 3.8.1.
For the Laurent rows use \(u=b=0\) and \(\mu=1\). OneLOop returns
the **finite** part first and the double pole last. No external
integral library is linked to the HEPCAT test.

```fortran
program scalar_reference
  use avh_olo_foriregi
  implicit none
  real(8) s,t,u,v,b
  complex(8) result(0:2)
  read(*,*) s,t,u,v,b
  call olo_d0(result,0d0,0d0,0d0,0d0,s,t,u,0d0,v,b,1d0)
  print *,result
end program
```

## Null external legs without inverse Gram factors

The transverse part of a triangle contributes the metric coefficient
\(C_{00}(0,s,0,u,v,b)\). Its UV pole is \(1/4\). The finite part
returned by `null_triangle_metric` is
\[
 \frac12\int_{x,y\ge0,\ x+y\le1} dx\,dy\,
 \log\frac{\mu^2}{u(1-x-y)+vx+by-sxy-i0}.
\]
The integral along a line of fixed \(x\) involves the divided
difference of \(z\log z\). Its derivative gives the coincident limit.
This avoids the apparent \(1/s\) of a transverse projection, including
the case of unequal internal masses.

The mixed chiral box contributes twice the coefficient
\[
 D_{\rm mix}(s,t,u,v,b)=t(D_0+D_1+D_3+D_{13})-2D_{00}.
\]
Here the chord labels are ordered as in the scalar box above. The first
and third chord shifts are \(-p\) and \(P\), with \(2p\cdot P=t\).
The two translated spinor sandwiches give \((1-x_2)(1-x_4)\).
Closing the two remaining loop-momentum insertions gives the metric
moment. For a finite box, with \(F\) the denominator before squaring,
this becomes the simplex integral of
\[
 \frac{t(1-x_2)(1-x_4)+F}{F^2}=
 \frac{(u+t)x_1+(v+t)x_3+bx_4-sx_1x_3}{F^2}.
\]
The implementation `null_mixed_box` integrates the partition of
\(x_2+x_4\) analytically. The ratio \((x_2+x_4)/(x_1+x_3)\)
can be rotated down on the \(s\) cut or up on the \(t\) cut. The two
remaining integrals are checked under quadrature refinement. Neither
the simplex expression nor this evaluation divides by \(s+t\).

For a single photon link \(u=b=0,\ v>0\), write \(C_i\) for the
triangle left after removing line \(i\). Integrating the simplex
derivatives along \(x_1-x_2\) and \(x_1-x_4\) in the regulated
integral gives
\[
 D_{\rm mix}=tD_0+2C_1-C_2-C_4+
 \int_{\rm simplex}\frac{x_3(v-2s-sx_1)}{F^2}.
\]
The last integral is finite. The first terms carry the soft and
collinear poles. In the fully massless case set
\(L_j=\log(\mu^2/(-j-i0))\), \(j=s,t\), and
\(H=-[(L_s-L_t)^2+\pi^2]/[2(s+t)]\). The Laurent coefficients are
\[
 \frac{2}{s},\qquad \frac{2L_t}{s},\qquad
 \frac{L_t^2+2tH}{s}-s\,\partial_s H.
\]
At \(s+t=0\), \(H\) is an analytic logarithmic divided difference.
The code evaluates its series and derivative together there and
nearby. The nonzero \(s,t\) cuts and the physical infrared poles remain.
The Mathematica output uses `LoopC00` and `LoopMixedD`.
The tests compare the individual Laurent coefficients with independent
COLLIER tensor coefficients near \(s+t=0\), check the exact limit, and
repeat the four-fermion comparison with MadLoop.
