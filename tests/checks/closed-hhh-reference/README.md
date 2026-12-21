# Signed three-Higgs vertex at model 1 masses

[hhh.py](hhh.py) calculates the on-shell three-Higgs amplitude with all
three squared momenta $H=M_h^2$ and zero widths. This requires complex
external momenta. No physical Higgs decay into two equal Higgs bosons
exists, so a real-momentum MadLoop decay comparison is unavailable.

[reference.csv](reference.csv) contains two scales for each of the
bosonic, fermionic and combined contributions. The three sectors
share the Born amplitude $-3H/v$. The proper vertex and counterterm
are given separately. Pole coefficients multiply
$1/\epsilon-\gamma_E+\log(4\pi)$. The total finite correction in GeV is

$$
 7.71686864432856 - 0.0000315801432633708\,i .
$$

The smaller bosonic contribution is real and negative. All absorptive
terms come from the light fermions. At both scales the UV and IR
coefficients vanish separately for bosons and fermions. This is a
numerical check of the continued amplitude and the real on-shell
subtraction convention.

## Direct Feynman calculation

Write $a=m^2$, $A=A_0(a)$, $B=B_0(H,a,a)$ and
$T=C_0(H,H,H,a,a,a)$. The loop factor $1/(16\pi^2)$ is understood.
Use the independent [on-shell shifts](../charged-decay-reference)
with the cubic shift

$$
 -\frac{3H}{v}\left[
   \frac{\delta M_h^2+\delta t/v}{H}-\frac{\delta v}{v}
      +\frac{3}{2}\delta Z_h\right].
$$

For the Higgs run the scalar triangle with three cubic vertices and
a cubic-quartic bubble with three assignments and symmetry factor
$1/2$. For each fermion loop there are two orientations and one
closed-line sign. Two-component spinor matrices obey
$\mathrm{tr}(P_i\bar P_j)=2p_i\cdot p_j$. Thus the sum of the two
chiral traces is $4m(m^2+\sum_{i<j}p_i\cdot p_j)$ before integration.
Including couplings and colors, the contribution is

$$
 -8 N_c \frac{m^4}{v^3}\left[\left(4a-\frac{3H}{2}\right)T+3B\right].
$$

For a massive vector use the unitary gauge spin products in the
[reference calculation](../ew-reference). With $r_{ij}=p_i\cdot p_j$,
the triangle trace is
$D-\sum_i p_i^2/a+\sum_{i<j}r_{ij}^2/a^2-r_{12}r_{23}r_{31}/a^3$.
The bubble trace is $D-(p_1^2+p_2^2)/a+r_{12}^2/a^2$.
The script checks the reduction by substituting
$2r_{ij}=(p_i^2-a)+(p_j^2-a)+2a-H$, canceling denominators and
integrating the surviving terms. The product $D B$ leaves the
finite term $-2$ from $D=4-2\epsilon$. Include both charged
orientations for the W.

## Sheet of the scalar triangle

For the independent scalar reference, write $x+y+z=1$ and use polar
coordinates in the equilateral simplex around $(1/3,1/3,1/3)$. The
measure is $r\,dr\,d\theta/\sqrt3$. In each of six equivalent sectors
$0\le\theta\le\pi/3$, the radius runs to $1/(\sqrt6\cos\theta)$.
The denominator is $d+s r^2/2-i0$, where $d=a-s/3$. Hence

$$
 T=-\frac{6}{\sqrt3\,s}\int_0^{\pi/3}
 \left[\log\left(d+\frac{s}{12\cos^2\theta}-i0\right)
       -\log(d-i0)\right]d\theta .
$$

The first pinch is $s=3a$. For $3a<s<4a$ every radial segment crosses
the pole. Above $4a$ only angles larger than
$\arccos(1/(2\sqrt{1-3a/s}))$ cross it. This fixes $\Im T<0$.
In contrast $\Im B>0$ above $4a$. At model 1 the imaginary contributions
to the vertex are $-3.15275397483801\times10^{-5}$ from the bubble
terms and $-5.26035149907192\times10^{-8}$ from the triangles.
Reversing the boundary value for both integrals conjugates the result.

[triangles.csv](triangles.csv) contains all twelve relevant masses and
five unit-mass controls on the two sides of the two branch points.
[check.f90](check.f90) independently checks all 17 values with
binary128 COLLIER. The largest relative difference was
$3.34\times10^{-21}$.

## Reproduction

Run from the repository root with Python 3, NumPy, SymPy and mpmath.
The additional scalar check uses GNU Fortran and a binary128 COLLIER
build. Adjust the MadGraph path as needed. Skip the build step when
reusing an existing library.

~~~sh
r=tests/checks/closed-hhh-reference
b=tests/results/closed-hhh-reference
mkdir -p "$b"
python3 -B "$r/hhh.py" "$b"
cmp "$b/reference.csv" "$r/reference.csv"
cmp "$b/triangles.csv" "$r/triangles.csv"

bash csource/qed_nlo/build-collier-quad.sh "$PWD/../MadGraph" "$PWD/$b/quad"
col="$PWD/$b/quad/COLLIER-1.2.9"
gfortran -O2 -I"$col/modules" "$r/check.f90" -L"$col" -lcollier -Wl,-rpath,"$col" -o "$b/check"
"$b/check" < "$b/triangles.csv"
~~~

Tiny cancellation residuals near zero can differ in the last digits
across versions of the numerical libraries.
