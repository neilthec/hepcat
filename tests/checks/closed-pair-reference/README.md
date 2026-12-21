# On-shell h and Z vertices below the charged-pair threshold

[closed.py](closed.py) evaluates both vertices independently by a
two-component Feynman calculation. The top and antitop have the masses
from [model 1](../../../models/vars1.mdl), as do the other particles in
the loop. We use the Thomson charge, zero widths, diagonal quark mixing,
real on-shell counterterms, and two scales $\mu=M_Z,2M_Z$.
[reference.csv](reference.csv) contains 32 signed amplitudes, with one
fixed matching color. Each row gives the complex Born amplitude, UV
and IR coefficients, and the finite virtual correction. The two
columns of each complex number give its real and imaginary parts.
The pole convention is $\Delta=1/\epsilon-\gamma_E+\log(4\pi)$.
Both coupling orders refer to the same Born amplitude.

## Continuation of the spinors

For $M=M_h,M_Z$ and $m=m_t$ set $E=M/2$ and
$k=+i\sqrt{m^2-E^2}$, the continuation of $\sqrt{s/4-m^2}$ from
$s+i0$. The first outgoing particle is along $+z$. Both momenta
in the loop calculation follow the fermion arrow, giving
$p=(E,0,0,k)$ and $q=(-E,0,0,k)$. They obey $p^2=q^2=m^2$ and
$(p-q)^2=M^2$. Define $f=\sqrt{E+k}$, $g=m/f$. For the two spin
columns $(-,+)$ take the two-component basis $B=(\xi_-,\xi_+)$
with $\xi_-=(0,1)^T$ and $\xi_+=(1,0)^T$. Then

$$
 u_L=B\,{\rm diag}(f,g),\quad u_R=B\,{\rm diag}(g,f),\qquad
 v_L=B\,{\rm diag}(g,f),\quad v_R=-B\,{\rm diag}(f,g).
$$

The dual row is analytically continued from physical momenta. Acting
on these coefficients with complex conjugation after continuation would
change the sheet. In the code, the left input to the ordinary dual
operation therefore has $f^*,g^*,k^*$, so the resulting row retains
$f,g,k$. The loop momentum itself is independent. The tensor integral
takes the complex shifts on the original sheet.

The scalar selects equal daughter helicities. For the Z use the
longitudinal component for equal helicities and
$(X+i h_1 Y)/\sqrt{2}$ for opposite helicities. Here $h_1$ and
$h_2$ count twice the continued helicities. Reconstructing the complete
Cartesian current checks the unselected components. A second calculation
rotates the transverse basis and changes $k$ to $-k$ together with
$h_i\to-h_i$. The diagonal Z coefficient changes sign and all other
coefficients are unchanged.

## Independent loop calculation

We use the [charged-decay calculation](../charged-decay-reference)
for the two internal fermion links and on-shell shifts. For one
fermion and two massive bosons, [the open spinor line](../ew-boson-vertex-reference)
is contracted with both massive polarization tensors at the complex
momenta $p-\ell,\ell-q$. The angular integration and the direct trace
retain their $D=4-2\epsilon$ parts before multiplying the poles.
[tensor.f90](tensor.f90) uses COLLIER in binary128 precision for
the resulting rank-six Cartesian triangles. No HEPCAT coefficients
or MadLoop data enter this calculation.

The complex spin basis alone does not imply a discontinuity. In the
massless exchange term, $\phi=2\arcsin(M/(2m))$ gives the real soft
coefficient

$$
 \frac{\mathcal M_{\rm IR}}{\mathcal M_0}
 = \frac{2}{16\pi^2}
 \left(\phi\cot\phi-1\right)
 \begin{cases}
 e^2Q_t^2 & \text{electroweak},\\
 C_Fg_s^2 & \text{QCD}.
 \end{cases}
$$

The script checks this relation without dividing by a vanishing Born
coefficient. The weak $bW$ cut remains open for the real top mass.
The integral prescription retains its absorptive contribution even
when the external field shifts use real parts. For the closed
three-point kinematics there is no physical decay rate and no
real on-shell MadLoop decay point.

## Reproduction

Use Python 3 with NumPy and mpmath, GNU Fortran and quad-precision
COLLIER. Run from the repository root and adjust the MadGraph path as
needed. The first build can be skipped for an existing COLLIER tree.

~~~sh
r=tests/checks/closed-pair-reference
b=tests/results/closed-pair-reference
mkdir -p "$b"
bash csource/qed_nlo/build-collier-quad.sh "$PWD/../MadGraph" "$PWD/$b/quad"
col="$PWD/$b/quad/COLLIER-1.2.9"
gfortran -O2 -fPIC -shared -I"$col/modules" "$r/tensor.f90" -L"$col" -lcollier -Wl,-rpath,"$col" -o "$b/tensor.so"
python3 -B "$r/closed.py" "$b/tensor.so" "$b/check.csv"
cmp "$b/check.csv" "$r/reference.csv"
~~~

Numerical libraries and compilers can change the last digits.
[The regression](../sm-closed-pair.cpp) compares all signed coefficients
with a numerical tolerance. It separately integrates the real massless
exchange moments below threshold, tests the upper-rim sign above
threshold, and checks that physical decay routines reject these inputs.
