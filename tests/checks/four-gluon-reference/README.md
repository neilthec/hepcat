# Four-gluon Feynman comparison

[four.py](four.py) computes the complete virtual QCD correction at the
six positive quark masses in model 1. The strong coupling is in
\(\overline{\rm MS}\) with all six flavors active. The calculation
uses background-field Feynman gauge, the [two-component traces](../gluon-boson-reference/)
and [orbital vector insertions](../charged-boson-reference/), and the
[Cartesian tensor integrals](moments.f90). Its only inputs are the
external momenta, couplings and masses. The implementation is separate
from both HEPCAT and MadLoop.

The [signed linear](reference.csv) and [circular](circular.csv) tables
use the same orientations as the [W pair reference](../charged-boson-reference/).
The four digits are adjoint indices in the usual Gell-Mann order.
We use \(T^a=\lambda^a/2\). Charge conjugation pairs a fundamental
trace with its reversal. The three such trace pairs and three double
traces have one linear dependence for SU(3). The program checks that
the six color choices span that five-dimensional space, reconstructs
all 4,096 color entries and checks the redundant projection. It also
checks each tree color tensor separately. The [averages](averaged.csv)
divide the full sums of \(|B|^2\) and \(2 B^*V\) by \(4\cdot64\).
No final-state symmetry factor is included.

## Loop terms and subtraction

For every cyclic ordering keep each single insertion and all
possibilities for replacing two adjacent insertions by a quartic
interaction. The two adjoint color products at a quartic vertex
multiply the orbital anticommutator and spin commutator separately.
The pure gauge loop includes the ghost subtraction and a factor
\(1/2\). The dimensional correction is \(-2\epsilon\) times the
orbital trace, with UV and both IR orders retained. Closed massive
fermions carry their fundamental trace around the arrow. The final
sum includes both corrected ends and the transverse two-point
insertion in every exchange channel.

Put \(a=g_s^2/(16\pi^2)\), \(\beta_g=11C_A/3\) and
\(\beta_0=\beta_g-4n_fT_R/3\). With the massless bubble at zero
invariant defined as \(\Delta_{\rm UV}-\Delta_{\rm IR}\), the field
and coupling shifts multiply the tree by
\[
 a\left[\beta_0\Delta_{\rm UV}-2\beta_g\Delta_{\rm IR}
    -\frac{8T_R}{3}\sum_f\log\frac{\mu^2}{m_f^2}\right].
\]
All quarks are massive, so only the gluons give massless collinear
poles. We check the following two coefficients separately for each
color and spin, with all momenta taken as incoming,
\[
 V_{-2}=-4C_A a B,\qquad
 V_{-1}=a\left[-2\beta_g+
 2\sum_{i<j}{\bf T}_i\cdot{\bf T}_j
    \log\frac{\mu^2}{-2p_i\cdot p_j-i0}\right] B .
\]
The largest absolute discrepancy was below \(3.1\,10^{-15}\).
The UV, momentum replacement, redundant color and rerouting checks
were below \(1.8\,10^{-14}\). No real emission is included.

## Finite convention

The columns labelled `raw_re,raw_im` retain the COLLIER finite
coefficient after removing \((4\pi)^\epsilon\Gamma(1+\epsilon)\).
The MadLoop columns `re,im` instead remove
\((4\pi)^\epsilon\Gamma(1+\epsilon)
 \Gamma^2(1-\epsilon)/\Gamma(1-2\epsilon)\). Hence
\[
 V_{\rm ML}=V_{\rm raw}+\frac{\pi^2}{6} V_{-2}.
\]
The code verifies the native double-pole convention independently
using the massless triangle \(s C_0(0,0,s)\) at \(s=-\mu^2\), for which
the raw double and single poles and finite part are \(1,0,-\pi^2/6\).
Single-pole results do not depend on this conversion.

## Replay

Run from the repository root with Python 3, NumPy, mpmath, SymPy,
gfortran, CMake and MadGraph's copy of COLLIER.

~~~sh
r=tests/checks/four-gluon-reference
w=tests/results/four-gluon-reference
mkdir -p "$w"
bash csource/qed_nlo/build-collier-quad.sh "$PWD/../MadGraph" "$PWD/$w/quad"
c="$PWD/$w/quad/COLLIER-1.2.9"
gfortran -O2 -fPIC -shared -I"$c/modules" "$r/../gluon-boson-reference/box.f90" "$r/moments.f90" \
  -L"$c" -lcollier -Wl,-rpath,"$c" -o "$w/moments.so"
VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \
  python3 -B "$r/four.py" "$w" "$w"
for file in reference circular averaged; do
  cmp "$r/$file.csv" "$w/$file.csv"
done
~~~

Byte comparison assumes matching local compiler and library versions.
