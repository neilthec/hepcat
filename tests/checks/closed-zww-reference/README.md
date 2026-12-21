# Signed Feynman check of the continued Z W− W+ vertex

[zww.py](zww.py) evaluates all 27 external spin choices with the
real pole masses of [model 1](../../../models/vars1.mdl), all three
generations, diagonal mixing, zero widths and the Thomson charge.
The independent Feynman calculation uses only two-component traces.
It uses the unitary prescription for massive vector lines and the
metric sum for the photon. It shares the integral library COLLIER
with HEPCAT. No HEPCAT amplitudes enter this reference.

## Momentum and phase

The incoming Z is at rest and the outgoing pair is ordered $W^-,W^+$.
Put $W=M_W^2$, $Z=M_Z^2$, $E=M_Z/2$ and $k=i\sqrt{W-E^2}$.
In a right-handed frame with spatial axes $x,y,z$ take

$$
q=(E,0,0,k),\quad r=(E,0,0,-k),\qquad
X_L=(k,0,0,E)/M_W,\quad Y_L=(k,0,0,-E)/M_W.
$$

This is an analytic continuation to the three poles below the W-pair
threshold. The dual retains $k$ without conjugation. Scalar integrals
use the causal upper rim. The table does not represent a physical
two-body decay. Write $U,X,Y$ for the neutral and two charged
polarizations and strip off the common $i$. The Born amplitude is

$$
 B=g c_W\left[(X\cdot Y)(q-r)\cdot U+
  2(X\cdot r)(Y\cdot U)-2(Y\cdot q)(X\cdot U)\right].
$$

For $zLL,zxx,xxL,xLx$ the values in units of $2k g c_W$ are
$1+2E^2/W,1,2E/M_W,-2E/M_W$. The tree vanishes for all three
crossed transverse projections $zxy,xyL,xLy$. At one loop the
fermions give a nonzero $xyL=-xLy$, while $zxy$ stays zero.
The driver checks the rotations, CP relations and vanishing components
explicitly for each sector.

## Contractions and checks

The [boson contractions](../ew-ww-outgoing-reference/) include the
three triangles with a photon, Z or Higgs between the W ends and two
charged links. Two further triangles have a charged link between
these ends and both orders of Z and Higgs at the neutral end. The
five bubbles have a W pair at the neutral cubic vertex or a W
paired with a photon or a Z at either charged cubic vertex. We take
the Cartesian moments of all polynomials through rank six, with
the [continued transverse average and vector trace](../closed-hvv-reference/).
Internally the spatial coordinates are permuted cyclically to $z,x,y$
to put the pair along the first axis of the moment library.

For a fermion of mass $m$ next to the neutral insertion, take
$p=q$, $a=X$, $b=Y$ for the down member of a doublet. For the up
member take $p=r$, $a=Y$, $b=X$. Write $P=q+r$ and use the
[two-component matrix and adjugate](../ew-ww-reference/) in

$$
 \operatorname{tr}[U\overline{(\ell-P)}b\overline{(\ell-p)}a\bar\ell],
 \qquad m^2\operatorname{tr}[\bar U b\overline{(\ell-p)}a].
$$

These multiply $g(T_3-Qs_W^2)/c_W$ and $-gQs_W^2/c_W$ respectively,
with the common factor $N_c g^2/(32\pi^2)$. The pole of the
left-handed trace carries the metric factor $(2-D)/(-2)$.
The code uses the same routing and ordering rule for all members,
including neutrinos. The mass-independent odd-trace ambiguity cancels
in a complete generation because the color-weighted sums of charges
and of $T_3$ both vanish. The test checks these sums per generation,
the electromagnetic and broken neutral identities of the
[fermion triangle](../ew-ww-reference/reference.py), and vanishing
odd projections in a separate common-mass control. The common mass
of 35 GeV in that control does not enter the table.

Real pole shifts at fixed external kinematics give

$$
\delta B = B\left(\frac{\delta e}{e}-\frac{\delta s_W}{s_W}
 +\frac{\delta c_W}{c_W}+\delta Z_{WW}+\frac12\delta Z_{ZZ}
 +\frac{s_W}{2c_W}\delta Z_{AZ}\right).
$$

The last term is the external photon admixture on the Z leg.
The boson sector contains the infrared pole

$$
 V_{\rm IR}=\frac{2e^2}{16\pi^2}\big[(\phi-\pi)\cot\phi-1\big]B,
 \qquad \cos\phi=Z/(2W)-1,\quad 0<\phi<\pi.
$$

The driver checks cancellation of the UV pole, the soft pole,
the shift by $V_{\rm IR}\log 4$ between $M_Z$ and $2M_Z$, and
a repeat with the loop origin moved to the last link. The largest
absolute residual among these checks is below $2.3\times10^{-15}$ GeV.

## Reading and reproducing the table

[reference.csv](reference.csv) gives complex coefficients in GeV.
The sector labels designate boson loops, fermion loops or their sum.
The first three spin letters specify $U,X,Y$. The Born amplitude is
repeated for convenience. The proper and counterterm columns separate
the UV pole and finite contributions. The last three complex pairs
give the residual UV pole, the infrared pole and the finite virtual
term with no Born contribution. Poles multiply
$1/\epsilon-\gamma_E+\log(4\pi)$.

Use Python 3 with NumPy, mpmath and SymPy, gfortran and CMake. From
the repository root, build binary128 COLLIER and reuse the Cartesian
interface for the continued Higgs check.

~~~sh
r=tests/checks/closed-zww-reference
w=tests/results/closed-zww-reference
mkdir -p "$w"
bash csource/qed_nlo/build-collier-quad.sh "$PWD/../MadGraph" "$PWD/$w/quad"
c="$PWD/$w/quad/COLLIER-1.2.9"
gfortran -O2 -fPIC -shared -I"$c/modules" tests/checks/closed-hvv-reference/moments.f90 \
  -L"$c" -lcollier -Wl,-rpath,"$c" -o "$w/moments.so"
python3 -B "$r/zww.py" "$w/moments.so" "$w/reference.csv"
cmp "$r/reference.csv" "$w/reference.csv"
~~~

The last command checks exact replay on the same platform.
Rounding in the last digits may vary on other systems.
