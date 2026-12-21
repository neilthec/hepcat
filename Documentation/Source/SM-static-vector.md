# Photon at zero invariant mass between W poles

Use model 1 with real pole masses, zero widths and the Thomson charge.
In the W rest frame choose the nonzero null momentum dyad
$K_{12}=M_W$ with the other three entries zero. Write $M=M_W$,
$q=M\,1+K$, $r=-M\,1$. Thus $q^2=r^2=M^2$ and $K=q+r$.
For the photon use the identity dyad (t), the diagonal spin (z) or
$K/M$ (k) to test the Ward identity. Choose the initial W spin $Y$
along x, y or z. Boost the outgoing W spin $X_0$ from rest as
$X=(1+K/(2M))X_0(1+K/(2M))$. The two factors on this sheet are
analytic. Use bilinear spin contractions throughout.

With photon spin $U$ the amplitude divided by the electric coupling is

$$
 F_1(X\cdot Y)((q-r)\cdot U)
 + F_2[(X\cdot K)(Y\cdot U)-(Y\cdot K)(X\cdot U)]
 - \frac{F_3}{2M^2}(X\cdot K)(Y\cdot K)((q-r)\cdot U).
$$

The tree coefficients are $1,2,0$. For the one-loop corrections,
denote the projection divided by $eM$ with the three spin letters
in the order $U,X_0,Y$. Then
$\delta F_1=-tzz/2$, $\delta F_2=2zxz$ and
$\delta F_3=\delta F_2-9\delta F_1-4txx$.
The shifts of the magnetic and quadrupole moments normalized to
the charge are $\delta F_2-2\delta F_1$ and
$2\delta F_1-\delta F_2+\delta F_3$. Their units include the W
charge, with factors $1/(2M)$ and $1/M^2$, respectively.

## Static integration

The three-point spin products use the [massive vector contractions](SM-vector-triplet.md).
The photon couples two equal-mass links whose momentum difference
is null. Their squared mass is $a$, the third squared mass is $b$,
and the other two invariants are $s$. The Gram determinant vanishes.
Divide the sum $t$ of the two parameters between them in proportions
$u,1-u$. The denominator
$\Delta=b+(a-b-s)t+st^2-i0$ is independent of $u$. A monomial with
powers $i,j$ on those links and $v$ on the spectator has weight
$B(i+1,j+1)t^{1+i+j}(1-t)^v$, including the Jacobian.

For $g$ metric contractions and $\ell$ chord indices multiply by
$(-1)^\ell$ and integrate the following kernels from zero to one.

* For $g=0$ use $-1/\Delta$.
* For $g>0$ use $\Delta^{g-1}/[2^g(g-1)!]$ times
  $\Delta_\mathrm{UV}+H_{g-1}+\log(\mu^2/\Delta)$.
* If $b=0$, $a=s$ and $i=j=g=0$, the endpoint gives
  $[\Delta_\mathrm{IR}+\log(\mu^2/s)+2H_v]/(2s)$ before the chord sign.

Here $H_n$ is the harmonic sum, $H_0=0$. The implementation preserves
the causal discontinuity when the quadratic crosses zero. If an internal
mass is much larger than the external scale, the positive integrand
is integrated on subintervals to avoid unstable forward recurrence.
The reduction applies to every cyclic routing of this kinematic class.

## Using the result

~~~cpp
using namespace hepcat::sm_loop;
const auto in=model_ew_inputs(sm);
const auto f=sew_static_vector(sm);
const auto v=evaluate_static_vector(f,sm,in);
std::cout << f.dipole.latex() << '\n' << v.dipole.finite << '\n';
const auto t=sew_photon_triplet(sm,"txx");
std::cout << t.loop.mathematica() << '\n';
~~~

Build with HEPCAT_SM_PAIR enabled. From the repository root

~~~sh
"$build/hepcat-loop-formulas" models sm AWW.quadrupole latex
"$build/hepcat-loop-formulas" models sm AWW.zxz.loop mathematica
out=tests/results/static-w
"$build/hepcat-sm-loop" models static-vector --spinas "$out"
cmake -S "$out" -B "$out/build" -DHEPCAT_BUILD="$build" -DSPINAS_ROOT="$SPINAS_ROOT"
cmake --build "$out/build" --parallel 2
"$out/build/pair-run" models
ctest --test-dir "$build" -R '^sm_(static_vector|pair_integrals)' --output-on-failure
~~~

The client reconstructs each spin amplitude from three coefficients.
The 77 expressions contain the tree, proper term, shift and loop
for 18 spins, plus the five dimensionless shifts. The
[Feynman reference](../../tests/checks/static-ww-reference/) tests
these at two scales and resolves the boson and fermion parts.
Real on-shell subtraction leaves an imaginary charge correction
from the W decay cut. The two charge-normalized moments remove this
common factor. The [spacelike MadLoop test](../../tests/checks/static-ww-madloop/)
checks these combinations only. It cannot measure the common phase
or provide a real three-particle decay at zero transfer.
