# Exchange contributions in neutrino annihilation

[exchange.py](exchange.py) checks \(\nu_i\bar\nu_i\to\nu_i\bar\nu_i\)
and \(\nu_i\bar\nu_i\to\ell_i^-\ell_i^+\) for the three generations
of model 1. It uses Feynman rules in two-component spinors and unitary
gauge for the massive vectors. The calculation uses no HEPCAT amplitudes,
counterterms or generated code. It shares COLLIER with HEPCAT.

The [12 neutral amplitudes](neutrino.csv) and [48 charged amplitudes](charged.csv)
use the spin and phase conventions of the [distinct-pair check](../neutral-pair-reference/).
The beam neutrino travels along \(+z\) and the outgoing fermion lies
in the \(xz\) plane with positive transverse momentum. At
\((\sqrt s,\cos\theta)=(500,0.4),(800,-0.27)\) we use both
\(\mu=M_Z,2M_Z\), in GeV. The four spin labels give twice the physical
helicities. The tree amplitude is signed. `ir_re,ir_im` give the
complex coefficient of \(1/\epsilon-\gamma_E+\log(4\pi)\) after UV
subtraction. `re,im` give the finite coefficient in the same convention.
Charged leptons have their actual masses. All widths vanish. We take
diagonal flavor mixing, the Thomson charge and real on-shell mass
and residue shifts.

## The crossed terms

Let \(p_1,p_2\) be the incident momenta and \(p_3,p_4\) the final ones.
Write \(P=p_1-p_3\), \(t=P^2\). We evaluate the direct annihilation
terms with [pairs.py](../neutral-pair-reference/pairs.py), then evaluate
the exchange terms separately. Anticommuting the fermions gives
\[
 {\cal M}={\cal M}_s-{\cal M}_t.
\]
For the neutral case the two tree numerators have opposite signs.
We check this before combining the two terms. The proper elastic
neutrino vertex is evaluated in the Breit frame with the momenta
\((E,0,0,\pm E)\) and \(E=\sqrt{-t}/2\). All spin projections give the
same chiral coefficient times the tree vertex.

For the charged case both \(\nu_i\to\ell_i^-\) and
\(\bar\nu_i\to\ell_i^+\) are evaluated with their own external
spinors. A boost and a rotation put each pair of momenta in a
two-dimensional plane. The Cartesian moments through rank six act
on the polynomial two-spinor products for the Z exchange across
the fermion line and for each \(WZ,W\gamma,Wh\) pair. The external
current is transformed back before contraction. We check the result
after rotating each pair of transverse axes.

The charged currents \(X,Y\), including the weak couplings, are not
conserved at finite charged-lepton mass. Write
\(L=(X\cdot P)(Y\cdot P)/t\) and \(T=X\cdot Y-L\).
With \(w=M_W^2\), the exchange tree and its insertion are
\[
 B_t=\frac{T}{t-w}-\frac{L}{w},\qquad
 V_\Sigma=-\frac{\Sigma_T(t)-\delta w}{(t-w)^2}\,T
           -\frac{\Sigma_L(t)-\delta w}{w^2}\,L .
\]
Each proper current correction uses the same two projections as the
tree. The remaining counterterm multiplies \(B_t\) by
\(2(\delta e/e-\delta s_w/s_w)+\delta Z_{\nu,L}+\delta Z_{\ell,L}\).

## Longitudinal insertion

For the vector bubble let \(K=k^2\), \(R=(k+P)^2\), \(r=(K+R-t)/2\)
and \(a,b\) the two internal squared masses. Projecting the two cubic
vertices along \(P\) gives
\[
 N_L=\frac{(D-2)(R-K)^2+K^2+R^2-2r^2-(R/a+K/b)(KR-r^2)}{t}.
\]
For a photon on the second line omit \(K/b\). The vector and Higgs
bubble gives \(1-(R-K-t)^2/(4ta)\). The quartic terms are common to
both projections. We reduce the polynomials against \(K-a,R-b\)
and keep the first derivative in \(D\) multiplying each UV pole.
For a closed fermion doublet put \(m_x^2=(1-x)m_u^2+xm_d^2\) and
\(U=x(1-x)\). Its two contributions follow from
\[
 \binom{\Sigma_T}{\Sigma_L} =
 \frac{N_c g^2}{16\pi^2}\int_0^1\!dx
 \binom{2tU-m_x^2}{-m_x^2}
 \left[\Delta_{\rm UV}+\log\frac{\mu^2}{m_x^2-tU}\right].
\]
This projection retains the small external mass terms sensitive to
the longitudinal insertion.

## Boxes and checks

For each pair of exchange lines we use the [independent polynomial
division](../ew-weak-lower-reference/) on both open fermion lines.
The crossed box calculation uses the momentum ordering
\(p_1,-p_3,-p_2,p_4\). In the neutral channel we include both ZZ
orders and the allowed WW order. The charged channel has both WZ
and ZW orders, each with both endpoint assignments, and one assignment
each for Wh and \(W\gamma\). Reversing \(k\to P-k\) permutes the
internal masses and supplies a second integral check. Varying the
COLLIER soft pole in the box calculation retains the absorptive
contribution of the timelike final pair.

The script checks every UV pole, the forbidden spin slots and the
predicted [final-state soft pole](../neutral-pair-reference/). It also
checks that the finite part changes by \(\log(4)V_{\rm IR}\) at
the second scale. The largest residual for those checks is below
\(1.2\times10^{-14}\) relative to the tree spin norm.

## Replay

Run from the repository root with Python 3, NumPy, SymPy, mpmath,
GNU Fortran and CMake. The COLLIER build needs a fresh directory.

```sh
r=tests/checks/exchange-pair-reference
w=tests/results/exchange-pair-reference
mkdir -p "$w"
bash csource/qed_nlo/build-collier-quad.sh "$PWD/../MadGraph" "$PWD/$w/quad"
c="$PWD/$w/quad/COLLIER-1.2.9"
gfortran -O2 -fPIC -shared -I"$c/modules" "$r/../ew-weak-lower-reference/moments.f90" \
  "$r/pole.f90" -L"$c" -lcollier -Wl,-rpath,"$c" -o "$w/ew-weak-lower-reference.so"
gfortran -O2 -fPIC -shared -I"$c/modules" "$r/../ew-ww-current-reference/moments.f90" \
  -L"$c" -lcollier -Wl,-rpath,"$c" -o "$w/ew-ww-current-reference.so"
python3 -B "$r/exchange.py" "$w" "$w/neutrino.csv"
python3 -B "$r/exchange.py" "$w" "$w/charged.csv" --charged
cmp "$r/neutrino.csv" "$w/neutrino.csv"
cmp "$r/charged.csv" "$w/charged.csv"
```

The last two commands check exact replay on the same platform.
Rounding can differ across platforms.
