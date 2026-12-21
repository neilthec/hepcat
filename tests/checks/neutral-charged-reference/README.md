# Neutral bosons to massive charged pairs

[massive.py](massive.py) computes a signed, independent Feynman
reference for AA, AZ, Ah, ZZ, Zh and hh scattering to the nine charged
fermion pairs in model 1. The fermion numerators are two-component
spinor matrices and their adjugates. No HEPCAT amplitude, subtraction
coefficient, numerical export or MadLoop value is used as input.
The tensor integrals use COLLIER.

## Reading the results

The first incident momentum is along \(+z\), the outgoing fermion at
angle \(\theta\) has positive \(x\) component and the antifermion
travels opposite to it. The grid \((\sqrt s,\cos\theta)\) is
\((300,0.3),(500,-0.4),(800,0.27)\) in GeV. For a top pair we start
at \(400\) GeV to be above threshold. We use \(\mu=M_Z\), zero widths,
the model masses in the Yukawa couplings and diagonal mixing.
In particular the up, down and strange quarks are massive.

The [linear](reference.csv) and [circular](circular.csv) tables use
the [neutral incident spin basis](../neutrino-boson-reference/).
All helicities are doubled. The outgoing spinors are those of the
[charged-pair reference](../charged-pair-full-reference/).
There are 2,700 electroweak rows and another 1,800 QCD rows per table.
Each row gives the signed complex tree coefficient, soft pole and
one-loop finite coefficient. The EW contribution includes the virtual
photon. The QCD contribution is one virtual gluon with its on-shell
shifts. All coupling factors are included. The pole multiplies
\(1/\epsilon_{\rm IR}-\gamma_E+\log(4\pi)\).
The rates still require real radiation and subtraction.

The color tensor is a single Kronecker delta for a quark pair.
The tables give its coefficient. The tree is repeated in the two
coupling sectors. For a fixed spin form \(2N_c B^*V\), taking
\(N_c=3\) for quarks and one for leptons. Sum over the outgoing
spins and average over the physical spins of each incident boson.
There is no additional identical-particle factor.

## Direct calculation

The matrix products retain separate left and right Weyl spinors.
A fermion line of momentum \(k\) transmits \(\bar k\) or \(k\) at
fixed chirality and \(m\) for a change of chirality. All factors
share the denominator \(k^2-m^2+i0\). Starting from the antifermion
end, distribute the incoming fields over the internal fermion and the
boson connecting the external spinors, preserving both orders on each
line. There is also a two-field insertion on the boson. The
[neutrino reference](../neutrino-boson-reference/) supplies the
background charged and neutral insertions. On the charged line we
absorb the sign of \(2T_3\) into the scalar endpoints. If \(m\)
is the external mass and \(m'\) its partner mass, the two scalar
couplings at the incoming end are \(-\sqrt2 m'/v\) on the left
spinor and \(+\sqrt2 m/v\) on the right. The outgoing couplings
are interchanged. This fixes the sign of the mixed scalar-vector
terms independently of the doublet.

For a vertex or a self-energy, continue the contracted spin factors
before removing the UV pole. With a vector coupled to both ends
and a vector insertion on the fermion, the angular coefficient is
\((2-D)^2/D\). Replacing the four-dimensional projected numerator
\(4/D\) gives a finite change of minus twice that UV pole. On a
scalar endpoint the correction is minus one pole. A scalar insertion
halves each coefficient. For a vector insertion on the boson, the
projected orbital term receives minus one pole between vector
endpoints. In a self-energy the vector contractions give \(2-D\)
on momentum and \(D\) on mass. Higher powers multiply finite
four-point integrals. The [pole selector](ir.f90) extracts the
single soft coefficient by changing the dimensional IR constant
while leaving the UV convention fixed.

For both orders of fermion exchange we insert a corrected vertex at
either end and the full two-point correction in between, including
the internal mass shift. The neutral s channel includes the three
possible corrected sources, the corrected outgoing current, the
transverse and longitudinal Z terms, photon and Z mixing, and the
scalar two-point term. Neutral fermion triangles sum complete
generations. The boson loops are in the background-field quantum
Feynman gauge as in the [neutral four-boson
calculation](../neutral-boson-reference/). The gauge of the background
propagators is unitary. The Thomson charge and angle, real pole
mass shifts, external residues and the variation of the scalar
potential are included. The latter contains the tadpole shift
of the cubic coupling. All external residues are counted once.

## Pole and phase controls

For mass \(m\) write \(r=s/(2m^2)-1\). The independent massive
soft prediction is
\[
 V_{\rm IR}=
 \frac{2c}{16\pi^2}\left[
 \frac{\operatorname{acosh} r-i\pi}{\sqrt{1-r^{-2}}}-1\right]B,
 \qquad c=e^2 Q^2\ \text{or}\ C_F g_s^2 .
\]
The program also checks the UV cancellation and moves the loop origin
to the last denominator. Before crossing, it compares the h and Z
vertices for the eight open flavors with the [independent unitary-gauge
decays](../charged-decay-reference/).

A top quark at the real input mass can decay to \(bW\). The real
on-shell prescription drops the imaginary parts of the mass and
external-residue shifts. In a photon Ward test the dropped mass term
can leave an absorptive remainder. The primary tables retain the real
prescription, including its full complex loop result. For a separate
[diagnostic](complex-top.csv) we restore the imaginary shifts in both
external spinors, every top Yukawa variation and the exchanged top
mass, with unchanged real input momenta. This is a test of the
absorptive terms at fixed order. It does not introduce widths.
[ward.csv](ward.csv) gives the largest photon momentum replacement
at each point, divided by the tree spin norm, in both prescriptions.
The last column gives the largest real change in \(B^*V\) divided
by the spin-summed tree square.

The real prescription in the primary table uses the Feynman-gauge
quantum field residues. The [external residue transfer](residue.py)
evaluates those residues once more with the full physical vector
polarization sum. The two calculations agree in the imaginary
mass and right-residue shifts. In the left component we instead find
\(\operatorname{Im}(\delta Z_L^F-\delta Z_L^U)=0.012242926396920772\).
The [linear](physical-top.csv) and [circular](physical-top-circular.csv)
EW-only tables add \(i\operatorname{Im}(\delta Z_L^F-\delta Z_L^U)B_L\)
to the primary result. Each left endpoint of the uncontracted tree
contributes half of that term. All exchanged background fields already
use the physical projectors. This transfer retains real mass shifts,
unlike the complex diagnostic.

Across 4,500 rows the largest UV, predicted IR, Ward and loop-routing
residuals in units of the spin norm were \(3.23\,10^{-13}\),
\(7.88\,10^{-15}\), \(2.89\,10^{-13}\) and \(3.41\,10^{-12}\).
The Ward bound uses the complex diagnostic for the top. In the real
prescription the top Ward remainder reaches \(3.09\,10^{-3}\).
After restoring the absorptive shifts it is below \(1.90\,10^{-16}\).
Neither change affects the real circular-spin interference on this grid.

## Replay

Run from the repository root with Python 3, NumPy, mpmath, SymPy,
gfortran and CMake and a fresh binary128 build directory.

~~~sh
r=tests/checks/neutral-charged-reference
w=tests/results/neutral-charged-reference
mkdir -p "$w"
bash csource/qed_nlo/build-collier-quad.sh "$PWD/../MadGraph" "$PWD/$w/quad"
c="$PWD/$w/quad/COLLIER-1.2.9"
gfortran -O2 -fPIC -shared -I"$c/modules" "$r/../gluon-boson-reference/box.f90" \
  "$r/../neutrino-boson-reference/moments.f90" "$r/ir.f90" \
  -L"$c" -lcollier -Wl,-rpath,"$c" -o "$w/box.so"
gfortran -O2 -fPIC -shared -I"$c/modules" "$r/../ew-ww-reference/tensor.f90" \
  -L"$c" -lcollier -Wl,-rpath,"$c" -o "$w/triangle.so"
VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \
  python3 -B "$r/massive.py" "$w" "$w"
python3 -B "$r/residue.py" "$w" "$w"
for file in reference circular complex-top ward physical-top physical-top-circular; do
  cmp "$r/$file.csv" "$w/$file.csv"
done
~~~

The final comparisons test exact replay on the same machine.
Roundoff can differ across builds.
