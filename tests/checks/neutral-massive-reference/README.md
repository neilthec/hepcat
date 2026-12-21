# Independent signed check of the three Z decays to neutrinos

[neutrino.py](neutrino.py) calculates the unitary-gauge Feynman amplitude
for \(Z\to\nu_i\bar\nu_i\) in two-component spinors. It reads model 1
masses and couplings from `models/vars1.mdl`. The charged partners have
masses 0.0005, 0.105 and 1.777 GeV. All widths vanish. Quark mixing is
diagonal. The calculation uses neither HEPCAT amplitudes nor MadLoop
output.

## Signed amplitude

Write the Born coupling as \(g_L=e/(2s_W c_W)\). In
[reference.csv](reference.csv) the first columns give the neutrino
label, charged partner mass, \(M_Z\), \(\mu\) and \(g_L\).
The remaining columns give the one-loop amplitudes **divided by the
Born amplitude**. There is no interference factor of two. The proper
vertex has columns `vertex_uv`, `vertex_re` and `vertex_im`. The
on-shell shifts have columns `ct_uv` and `ct_re`. Their sum appears
in `uv`, `re` and `im`. A UV coefficient multiplies
\(1/\epsilon-\gamma_E+\log(4\pi)\). There are no infrared poles.
Widths or scattering rates are outside this test.

For each of the three triangles, we calculate all three spatial Z
polarizations in its rest frame and both outgoing helicity slots for
each spinor. Let \(B\) be that array for the Born amplitude. We form
the complex coefficient \(\sum B^*V/\sum |B|^2\) and check that
multiplying \(B\) by this number reproduces every entry of \(V\),
including the zeros. We also require \(\sum |B|^2=2g_L^2M_Z^2\).
The outgoing neutrino angle has \(\cos\theta=0.6\) in the first
calculation. A second calculation uses \(-0.27\), rotates the
transverse spin axes and reroutes the loop in the two-W contribution.

* For \(\nu_i\nu_i Z\) and \(\ell_i\ell_i W\), the two open spinor
  products are affine in the loop momentum before contracting the
  massive vector. Keeping its longitudinal term gives rank four.
* For \(\ell_i WW\), both longitudinal terms, the fermion momentum
  and the WWZ interaction give terms through rank six.

The [independent neutral vertex code](../ew-ww-neutral-reference)
supplies the two-component couplings and [Cartesian moments](../ew-ww-current-reference/moments.f90).
The angular averages and closed spin contractions retain their terms
linear in \(\epsilon\) before multiplying the UV poles. As a result the
real finite vertex includes the rational contribution. COLLIER
evaluates the tensor moments with a 113-bit significand. Spinor
contractions use binary64.

## On-shell shifts

The relative shift is
\[
 \frac{\delta e}{e}-\frac{\delta s_W}{s_W}
 -\frac{\delta c_W}{c_W}+\frac12\delta Z_{ZZ}+\delta Z_{\nu L}.
\]
The final term includes both neutrino ends. The electric charge is
defined in the Thomson limit. We use the [unitary-gauge two-point
calculation](../ew-reference/unitary.py) for the bosonic contributions.
For each closed doublet we integrate the real W mass shift, splitting
the integral at the roots of its logarithm. We evaluate the Z
self-energy and its derivative using the equal-mass scalar bubble at
the model masses. Real on-shell shifts leave the full absorptive part
of the proper vertex.

For a partner and vector with squared masses \(a,b\), put
\(Q=\int_0^1 x[\Delta_{\rm UV}+\log(\mu^2/((1-x)a+xb))]dx\).
The contribution to the neutrino shift for coupling \(g\) is
\[
 \frac{g^2}{16\pi^2}
 \left[(2-D)Q+B+\frac{A(a)+a(B-Q)}{b}\right],
 \qquad B=B_0(0,a,b),\qquad D=4-2\epsilon .
\]
This form avoids division by the external invariant at the massless
pole. The last two terms are from the longitudinal spin product. We
evaluate both \(\mu=M_Z\) and \(2M_Z\) directly. The maximum absolute
residual under rotation, rerouting, UV cancellation and scale changes
was below \(9.6\times10^{-18}\).

The [MadLoop comparison](../neutral-massive-madloop) uses a different
gauge for the proper vertex and the on-shell shifts. Compare the
renormalized sums. The signed interference including its imaginary
projection equals \(2|B|^2(\mathrm{re}+i\,\mathrm{im})\). The maximum
difference over 144 fixed spins and 12 spin averages divided by the
averaged Born square was below \(5.5\times10^{-17}\).

## Reproduction

Use Python 3 with NumPy, SymPy and mpmath, GNU Fortran and the 113-bit
COLLIER build. Adjust the MadGraph path if needed. Run from the repository
root.

```sh
r=tests/checks/neutral-massive-reference
b=tests/results/neutral-massive-reference
mkdir -p "$b"
bash csource/qed_nlo/build-collier-quad.sh "$PWD/../MadGraph" "$PWD/$b/quad"
c="$PWD/$b/quad/COLLIER-1.2.9"
gfortran -O2 -fPIC -shared -I"$c/modules" tests/checks/ew-ww-current-reference/moments.f90 \
  -L"$c" -lcollier -Wl,-rpath,"$c" -o "$b/moments.so"
VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \
  python3 -B "$r/neutrino.py" "$b/moments.so" "$b/test.csv"
cmp "$r/reference.csv" "$b/test.csv"
```

Allow for rounding in the last digits on other platforms.
