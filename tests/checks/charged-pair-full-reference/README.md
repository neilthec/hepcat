# Signed virtual electroweak charged-pair checks

[full.py](full.py) evaluates all 16 spin assignments of
\(\ell^-\ell^+\to f\bar f\) for 21 distinct flavor pairs. The three
lepton channels are \(e\to\mu,e\to\tau,\mu\to\tau\). Each charged
lepton also annihilates to each of the six quark pairs. We use the
masses and Yukawa couplings of model 1, diagonal flavor mixing, zero
widths, the Thomson charge and real on-shell shifts.

This independent Feynman calculation uses two-component spinors,
unitary gauge for the massive vectors and a metric sum for the photon.
It reads no HEPCAT or MadLoop amplitudes, subtraction coefficients or
generated code. The integral library COLLIER is shared with HEPCAT.
The virtual electroweak result includes photons. The [virtual gluon
correction](../pair-gluon-reference/) is separate. Real radiation is
required for a finite inclusive rate.

## Reading the results

The two phase-space points have
\((\sqrt s,\cos\theta)=(500,0.4),(800,-0.27)\) with both
\(\mu=M_Z,2M_Z\) in GeV. The negative incident lepton points
along \(+z\). The outgoing fermion has positive \(x\) component
in the scattering plane. Spin labels are twice the physical
helicities in the order \(\ell^-,\ell^+,f,\bar f\).
There is one matching color and no spin average.

* [reference.csv](reference.csv) gives 1,344 signed amplitudes.
  `born` is the real tree coefficient. `ir_re,ir_im` and `re,im`
  give the complex soft pole and finite coefficient, respectively.
* [bare.csv](bare.csv) gives the same spin assignments with the
  unrenormalized corrections, the real on-shell shifts and the
  residual UV pole. The poles multiply
  \(1/\epsilon-\gamma_E+\log(4\pi)\). The one-point contribution
  is canceled consistently in all two-point insertions.

For a spin-resolved interference multiply the complex amplitude by
\(2N_c B^*\) where \(B\) is the tree. Sum and divide by four for
the average. Compare renormalized amplitudes between prescriptions.
The separate local and bare terms are convention dependent.
For a top final state the [external-residue conversion](../ew-pair-weak-reference/)
also matters for the imaginary amplitude in a linear gauge. This
reference uses the real projection of unitary-gauge residues.

## Calculation

The [two-component current integrals](../charged-decay-reference/)
are evaluated separately on the two lines. We retain the spatial
photon projections, all four Z projections and the scalar component.
The temporal Z component couples to the nonconserved axial current.
The two internal fermion contributions include A, Z, h and W exchange
with the actual partner mass. The two internal bosons can be
\(WW,ZZ,hh,Zh,hZ\). The tensor moments keep terms through rank six
and preserve the finite products of continued spin contractions
with UV poles.

For each exchanged pair let \(A,Z,H\) denote the electric, weak and
scalar currents and let subscripts \(i,f\) label the two ends.
The spatial dot products in the following five terms are Euclidean.
Write \(z=M_Z^2,\ h=M_h^2\). The products are
\[
 -\frac{\mathbf A_i\cdot\mathbf A_f}{s},\quad
 -\frac{\mathbf Z_i\cdot\mathbf Z_f}{s-z},\quad
 -\frac{\mathbf A_i\cdot\mathbf Z_f+\mathbf Z_i\cdot\mathbf A_f}{s-z},
 \quad-\frac{Z_i^0Z_f^0}{z},\quad-\frac{H_iH_f}{s-h}.
\]
The tree omits the mixed product. The exchange insertions multiply
these five terms in order by
\[
 -\frac{\Sigma_{AA}}s,\quad
 -\frac{\Sigma_{ZZ,T}}{s-z},\quad
 -\frac{\Sigma_{AZ}}s,\quad
 \frac{\Sigma_{ZZ,L}}z,\quad
 -\frac{\Sigma_h}{s-h}.
\]
The [bosonic](../ew-reference/) and [closed fermion](../ew-closed-pair-reference/)
insertions are evaluated at the actual energy and scale. We add
the shifts of the same five products and the mass and field
counterterms on the open lines. In the scalar current each
fermion pair contributes \(\delta m/m+(\delta Z_L+\delta Z_R)/2\).

The [box polynomial division](../ew-weak-lower-reference/)
runs over the nine ordered pairs from A, Z and h, each with
both endpoint assignments, plus the one allowed WW order.
It is repeated with the loop variable \(k\) replaced by \(P-k\).
For an exchange containing a photon the integral is evaluated at
two values of the simple infrared pole to extract the full complex
coefficient.

## Checks

The [massive eikonal prediction](../ew-pair-nlo-reference/) tests the
soft pole at each spin, including the phases of both timelike pairs
and the interference of the incident and final charges. We require
cancellation of the UV pole and the scale relation
\(V_{\rm fin}(2M_Z)-V_{\rm fin}(M_Z)=\log(4)V_{\rm IR}\).
The largest error of these checks and the reversed box routing was
below \(5.1\times10^{-15}\) relative to the tree spin norm.
As a separate cross-check at 400, 500 and 750 GeV, the 144 signed
model-1 amplitudes in the [earlier electron-beam calculation](../ew-pair-nlo-reference/reference.csv)
agreed within \(7.4\times10^{-16}\) in absolute amplitude.

## Replay

Run from the repository root using Python 3, NumPy, SymPy, mpmath,
gfortran and CMake. Choose a fresh binary128 COLLIER build directory.

```sh
r=tests/checks/charged-pair-full-reference
w=tests/results/charged-pair-full-reference
mkdir -p "$w"
bash csource/qed_nlo/build-collier-quad.sh "$PWD/../MadGraph" "$PWD/$w/quad"
c="$PWD/$w/quad/COLLIER-1.2.9"
gfortran -O2 -fPIC -shared -I"$c/modules" "$r/../ew-weak-lower-reference/moments.f90" \
  "$r/../exchange-pair-reference/pole.f90" -L"$c" -lcollier -Wl,-rpath,"$c" \
  -o "$w/ew-weak-lower-reference.so"
gfortran -O2 -fPIC -shared -I"$c/modules" "$r/../ew-ww-current-reference/moments.f90" \
  -L"$c" -lcollier -Wl,-rpath,"$c" -o "$w/ew-ww-current-reference.so"
VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \
  python3 -B "$r/full.py" "$w" "$w"
cmp "$r/reference.csv" "$w/reference.csv"
cmp "$r/bare.csv" "$w/bare.csv"
```

The last two commands check exact replay on the same platform.
Rounding can differ across systems.
