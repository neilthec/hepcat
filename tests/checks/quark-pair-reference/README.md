# Four-quark virtual amplitudes in two color channels

This independent Feynman reference uses the [two-component open
lines](../charged-pair-full-reference/), [charged currents](../semileptonic-current-reference/)
and [crossed kinematics](../elastic-pair-reference/) of the other
tests. It reads neither HEPCAT amplitudes nor MadLoop results.
Tensor integration uses COLLIER. The masses, Yukawa couplings, charges
and identity flavor matrix follow model 1, with zero widths.
We use the Thomson charge, real on-shell shifts and residues, unitary
gauge for massive vectors and the metric sum for the massless ones.
The strong coupling is in the six-active-flavor modified minimal
subtraction scheme with \(g_s=1.117\) held fixed for the scale test.
These are virtual amplitudes before real radiation and IR subtraction.

## Tables

The first three tables have \(i\bar i\to j\bar j\), where the fields
in the beam and field columns give \(i,j\).

* [reference.csv](reference.csv) covers the 12 pairs connecting different
  generations, with the earlier generation in the beam.
* [elastic.csv](elastic.csv) contains the six \(i=j\) channels.
* [partners.csv](partners.csv) contains \(u\to d,c\to s,t\to b\).
* [charged.csv](charged.csv) uses \(u_i\bar d_i\to u_j\bar d_j\)
  for all six ordered \(i\ne j\). The labels are the up-type fields.

The incident quark travels along \(+z\) and the outgoing quark has
positive \(x\) component. The grid is \((\sqrt s,\cos\theta)=(500,0.4)\)
and \((800,-0.27)\), each at \(\mu=M_Z,2M_Z\) in GeV. The four spin
labels give twice the physical helicities in the displayed order.
There is no spin or color average. Each of the 1,728 spin assignments
at these settings carries six complex coefficients, including zeros.

Write the ordered tensors as
\[
 S=\delta_{21}\delta_{34},\qquad
 O=T^a_{21}T^a_{34},\qquad {\rm tr}(T^aT^b)=\delta^{ab}/2.
\]
Columns color 1 and 8 give the coefficients of \(S,O\). The sectors
ew, mixed and qcd carry coupling powers \(e^4,e^2g_s^2,g_s^4\),
including the couplings. The pole multiplies
\(1/\epsilon_{\rm IR}-\gamma_E+\log(4\pi)\). The two ir columns
and the two final columns give ordered real and imaginary parts
of the pole and finite term. For distinct generations, born gives
the \(e^2\) tree in color 1 and the \(g_s^2\) tree in color 8.
The remaining tables split these as born_ew and born_gg in each
color. The Born columns repeat in each sector.

For a fixed spin and coupling order, sum
\(2(9 B_1^*V_1+2B_8^*V_8)\) over all matching Born and virtual
orders. Sum over spins and divide by 36 for the average. The imaginary
parts for open top channels retain the real-residue convention,
which requires a phase conversion before comparison with a calculation
using different external fields.

## Calculation

[four_quarks.py](four_quarks.py) forms the timelike neutral currents.
A photon inside a vertex can be replaced by the gluon, including
the quark residue and the mass shift of a Yukawa vertex. The
electroweak correction to a gluon source instead replaces the
exchanged photon in each internal fermion current, with the charge
of the actual fermion, including the partner on the W loop.
The pure QCD vertex adds the two-gluon current of weight \(C_A/2\)
to the abelian vertex of weight \(C_F-C_A/2\) and the quark residues.
The leading angular contraction of the nonabelian vertex has
coefficient \((4D-4)/D\). Its difference from the projected \(12/D\)
contributes \(-2\) times the current at \(D=4-2\epsilon\), before
the common loop coupling and color. The metric gluon and ghost
insertion gives \(C_A[5(\Delta+\log(\mu^2/(-s-i0)))/3+31/9]\).
All six massive quark bubbles enter with their own thresholds.
The coupling shift subtracts \(\beta_0\Delta\), with \(\beta_0=7\).

The two orientations of the gluon box have colors
\(2S/9+7O/6\) and \(2S/9-O/3\). A box exchanging one neutral
electroweak boson or W and one gluon carries \(O\). Every replacement
removes the photon charges of the two specific endpoints. In
[crossings.py](crossings.py) the crossed spinors and the longitudinal
polarization contractions are continued before integration.
The two spacelike currents are boosted into their respective
collinear frames. We transform the two chiral spinors with opposite
boosts and keep the time component of each nonconserved current.
For the exchange contribution interchange the middle spin indices,
send \(S\to S/3+2O,\ O\to4S/9-O/3\), then subtract this term from
annihilation. The explicit eight fundamental generators check the
color products, crossing and the norms of both tensors.

## Controls

For each positive-energy external pair let
\(r_{ij}=p_i\cdot p_j/(m_i m_j)\) and
\(c_{ij}=(\operatorname{acosh}r_{ij}-i\pi\delta_{\rm same})/
\sqrt{1-r_{ij}^{-2}}\), where same means two initial or two final legs.
The independent soft test applies
\[
 -\frac{g_s^2}{16\pi^2}
 \left[4C_F+2\sum_{i<j}c_{ij}\,T_i\cdot T_j\right]
\]
to the Born color vector, with outgoing color-charge signs. For
photons use the corresponding electric charges and their squared sum.
At fixed couplings the finite shift divided by \(\log 4\) equals
the soft pole plus \(\beta_0g_s^2 B_{\rm QCD}/(16\pi^2)\) in the pure
QCD sector, and just the soft pole otherwise. The UV cancellation,
soft matrix, scale, reversed box routing and transverse-axis rotation
tests all gave errors below \(9.3\times10^{-15}\) relative to the
Euclidean norm of the tree spin and color coefficients.

## Replay

Use Python 3, NumPy, mpmath, SymPy, gfortran and CMake. Run from the
repository root. The last four comparisons check exact replay on
the same platform. Roundoff may differ across builds.

```sh
r=tests/checks/quark-pair-reference
w=tests/results/quark-pair-reference
mkdir -p "$w"
bash csource/qed_nlo/build-collier-quad.sh "$PWD/../MadGraph" "$PWD/$w/quad"
c="$PWD/$w/quad/COLLIER-1.2.9"
gfortran -O2 -fPIC -shared -I"$c/modules" "$r/../ew-weak-lower-reference/moments.f90" \
  "$r/../exchange-pair-reference/pole.f90" -L"$c" -lcollier -Wl,-rpath,"$c" \
  -o "$w/ew-weak-lower-reference.so"
gfortran -O2 -fPIC -shared -I"$c/modules" "$r/../ew-ww-current-reference/moments.f90" \
  -L"$c" -lcollier -Wl,-rpath,"$c" -o "$w/ew-ww-current-reference.so"
export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python3 -B "$r/four_quarks.py" "$w" "$w"
python3 -B "$r/crossings.py" "$w" "$w"
for name in reference elastic partners charged; do
  cmp "$r/$name.csv" "$w/$name.csv"
done
```
