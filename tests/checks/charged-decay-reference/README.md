# Signed one-loop Feynman comparison for charged fermion decays

[charged.py](charged.py) and [weak.py](weak.py) evaluate 28 two-body
decays with the massive fermions of model 1. They read the numerical
inputs from `models/vars1.mdl`. Their amplitudes, pole shifts and
subtractions are independent of HEPCAT and MadLoop. The scalar
and tensor integrals share COLLIER with HEPCAT. We use unitary gauge
for the massive vector bosons and the metric contraction for the
photon and gluon. Real pole masses, zero widths, a diagonal quark
mixing matrix and the Thomson electric charge are used throughout.

## Reading the results

* [reference.csv](reference.csv) gives \(h,Z\to f\bar f\) for
  \(e,\mu,\tau,u,d,s,c,b\). The column `mass` gives the charged
  fermion mass in GeV. See the [separate neutrino check](../neutral-massive-reference).
* [weak.csv](weak.csv) gives \(W^\pm\) decays to three lepton and
  two quark doublets of either charge, \(t\to bW^+\) and
  \(\bar t\to\bar bW^-\). Columns `first,second` give the physical
  daughters in order. For a W decay the fermion is always first.

The axis points along the first daughter. `h1,h2` are twice the
physical outgoing helicities. Angular momentum selects one parent
spin. We remove the common phase so the Born coefficient is positive.
For the numerical projection we contract the full array over parent
spins with the conjugate Born array and divide by the square root
of its norm squared. We verify that this reconstructs the entire
one-loop array. Zero Born states are checked for a vanishing loop
before omitting them.

The two scales are \(\mu=M_Z,2M_Z\). `group` is `ew` for the complete
electroweak contribution including the photon, or `qcd` for the gluon
correction to quark decays. Both use the same tree. Do not count that
tree twice. `weight` is the final color sum and parent spin and color
average. It is \(N_c\) for a Higgs, \(N_c/3\) for a W or Z and \(1/2\)
for a top. Multiply \(\mathcal M_0^*\mathcal M_1\) by twice this weight
and sum the spins to compare against a spin-averaged interference.

The `vertex_` columns retain the proper correction before subtraction,
the `ct_` columns give real on-shell shifts and the remaining columns
give their sum. `uv` and `ir` multiply the respective poles in the
\(\Delta=1/\epsilon-\gamma_E+\log(4\pi)\) convention.
`re,im` give the finite complex coefficient. The imaginary parts of
both the soft pole and the finite term are retained. The 156 and 120
entries are virtual amplitudes. A finite inclusive rate also needs
real radiation.

## Spinor contractions

[The neutral vertex helpers](../ew-ww-neutral-reference) provide
two-component spinors and their couplings. In a triangle with two
internal fermions the momenta on the two sides of the central
interaction are \(p-k,q-k\), with both external momenta following
the fermion arrow. For example, the left links with a momentum in
both positions give
\[
 u_L^\dagger P(A)\,\bar P(p-k)\,P(X)\,
       \bar P(q-k)\,P(B)\,v_L.
\]
Here \(P\) denotes the two-component momentum or polarization matrix,
\(\bar P\) its adjugate and \(X\) the external polarization.
Opposite chirality entries carry the internal mass. For scalar
couplings we join the opposite ends. We keep both terms of the
massive vector sum between the two outer spinors. Before integration
this gives up to four powers of the loop momentum.

When the external particle couples to two bosons the open line
has instead one fermion link with momentum \(k\). We use the
[Cartesian tensor calculation](../ew-boson-vertex-reference) for
the two vector sums and the central coupling. The two internal
boson momenta are \(p-k,k-q\). In the charged-current calculation
the \(WWZ,WW\gamma\) signs depend on the order of the two lines
and on the charge of the external W. We compute both charge
assignments separately. A second integration moves the loop origin
to the first boson and rotates the two transverse spin axes.

The tensor integrals retain powers through rank six. The angular
factors and direct spin traces are continued to \(D=4-2\epsilon\)
before multiplying the UV poles. Changing COLLIER's infrared pole
input from zero to one isolates the complex soft coefficient. For
\(h,Z\to f\bar f\) the photon part of the proper amplitude is also
checked against the analytic pole
\[
 \frac{\mathcal M_{\mathrm{IR}}}{\mathcal M_0} =
 \frac{2 e^2 Q_f^2}{16\pi^2}\frac{\chi-i\pi}{\tanh\chi},
 \qquad \cosh\chi=\frac{s}{2m_f^2}-1 .
\]
For QCD we use the same massless vector integral with
\(e^2Q_1Q_2\) replaced by \(4g_s^2/3\), using the charges along the
fermion arrow. The strong coupling is the model value \(g_s=1.117\).

## On-shell subtraction

The [unitary-gauge calculation](../ew-reference/unitary.py) gives the
bosonic mass and field variations. We independently integrate the
real mass shifts and slopes for all six closed fermion doublets.
For the W slope we split the logarithm at its roots and integrate
the simple poles by principal values. The external shifts follow
from the pole and derivative of each massive fermion two-point function.
A massless neutrino uses the vector moment at zero invariant.
Only real on-shell shifts are included, also for the top.

For a Higgs coupling the fractional variation is
\[
 \frac{\delta m_f}{m_f}-\frac{\delta v}{v}
       +\frac{\delta Z_{HH}+\delta Z_{f,L}+\delta Z_{f,R}}2 .
\]
For the W it is \(\delta e/e-\delta s_W/s_W+
(\delta Z_{WW}+\delta Z_{1,L}+\delta Z_{2,L})/2\).
For the Z we vary each chiral coefficient
\(e(T_3-Qs_W^2)/(s_Wc_W)\), taking \(T_3=0\) on the right,
and include the field variations and \(eQ\delta Z_{AZ}/2\).
The QCD part varies only quark masses and residues. No finite
change of the Yukawa mass is made.

The checks include vanishing UV poles, routing and rotation,
the change of the finite part by \(\log 4\) times the remaining
single pole and, for the charged currents, charge conjugation.
The largest normalized residuals in this generation were below
\(2.0\times10^{-15}\) for the neutral decays and
\(3.5\times10^{-15}\) for the charged currents.

## Reproduction

From the repository root use NumPy, SymPy, mpmath, GNU Fortran and
a 113-bit COLLIER library. Adjust the MadGraph path as needed.

```sh
r=tests/checks/charged-decay-reference
b=tests/results/charged-decay-reference
mkdir -p "$b"
bash csource/qed_nlo/build-collier-quad.sh "$PWD/../MadGraph" "$PWD/$b/quad"
c="$PWD/$b/quad/COLLIER-1.2.9"
gfortran -O2 -fPIC -shared -I"$c/modules" tests/checks/ew-ww-current-reference/moments.f90 \
  -L"$c" -lcollier -Wl,-rpath,"$c" -o "$b/moments.so"
export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python3 -B "$r/charged.py" "$b/moments.so" "$b/reference.csv"
python3 -B "$r/weak.py" "$b/moments.so" "$b/weak.csv"
cmp "$r/reference.csv" "$b/reference.csv"
cmp "$r/weak.csv" "$b/weak.csv"
```

The final matrix products use binary64, so the last digits may
vary by platform.
