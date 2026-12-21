# Leptonic charged-current exchange

[leptons.py](leptons.py) checks all six ordered channels
\(\nu_i\ell_i^+\to\nu_j\ell_j^+\), \(i\ne j\), by an independent
Feynman computation. We use two-component spinors, unitary gauge for
the massive vectors and a metric photon sum. No HEPCAT or MadLoop
amplitude or counterterm enters the calculation. The integrals use
COLLIER, also used by HEPCAT.

## Conventions

[reference.csv](reference.csv) contains 96 signed amplitudes with the
masses of model 1, zero widths, diagonal flavor mixing, real on-shell
shifts and the Thomson charge. The two points are
\((\sqrt s,\cos\theta)=(500,0.4),(800,-0.27)\), each at
\(\mu=M_Z,2M_Z\), in GeV. The incident neutrino travels along \(+z\)
and the outgoing neutrino lies in the \(xz\) plane at positive \(x\).
The spin labels are twice the helicities in physical order. Both
neutrinos have negative helicity. For two positive-helicity
antileptons the tree tends to
\(-e^2 s(1+\cos\theta)/(2s_W^2(s-M_W^2))\)
in the limit of small masses.

`born` is the real tree coefficient. `ir_re,ir_im` give the
complex coefficient multiplying \(1/\epsilon-\gamma_E+\log(4\pi)\)
after UV subtraction. `re,im` give the finite coefficient.
Multiply each loop coefficient by twice the conjugate tree for its
interference. Sum over the four assignments and divide by two to
average the charged beam. A finite inclusive rate also needs radiation.

## Calculation

Let \(X,Y\) be the two currents including the charged-current
coupling. In the center of mass define \(T=-\mathbf X\cdot\mathbf Y\)
and \(L=X^0Y^0\). The tree and insertion read
\[
 B=\frac{T}{s-w}-\frac Lw,\qquad
 V_\Sigma=-\frac{\Sigma_T-\delta w}{(s-w)^2}T
           -\frac{\Sigma_L-\delta w}{w^2}L,\qquad w=M_W^2.
\]
Both projections matter at nonzero charged-lepton mass.
We use the [longitudinal vector contraction](../exchange-pair-reference/)
and the same two projections for the closed fermion doublets. For
one doublet, put \(a=m_u^2,b=m_d^2\), \(D=(1-x)a+xb-sx(1-x)\) and
\[
 I_n=\int_0^1 dx\, x^n\left[\Delta_{\rm UV}+\log\frac{\mu^2}{D-i0}\right].
\]
We integrate the real logarithms on either side of both roots. Here
\(s\) is above every doublet threshold. If \(r,t\) are the ordered
roots, the imaginary part is \(+\pi(t^{n+1}-r^{n+1})/(n+1)\).
After taking out \(N_c e^2/(16\pi^2 s_W^2)\), the longitudinal
and transverse contributions are \(-a I_0+(a-b)I_1\) and
\(-a I_0+(a-b)I_1+2s(I_1-I_2)\).

For each proper vertex we use the [two-fermion Z exchange](../charged-decay-reference/)
and the \(WZ,W\gamma,Wh\) triangles in the allowed orders.
We keep the direct metric trace contribution for all four components
of the W current, including the time component. Each end adds
\(\delta e/e-\delta s_W/s_W+(\delta Z_{L,\nu}+\delta Z_{L,\ell})/2\)
times its tree. We rotate the transverse axes and repeat.

The [box reduction](../ew-weak-lower-reference/) includes both
endpoint assignments of \(WZ,ZW\) and one each of \(W\gamma,Wh\).
We evaluate the boxes again with \(k\to p_1+p_2-k\). There is one
charged external particle at each end. With
\(R=p_2\cdot p_4/(m_i m_j)\) the predicted soft pole is real,
\[
 V_{\rm IR}=\frac{e^2}{8\pi^2}
 \left[\frac{\operatorname{acosh}(R)}{\sqrt{1-R^{-2}}}-1\right]B .
\]
The UV cancellation, routing, forbidden helicities, soft pole and
\(V_{\rm fin}(2M_Z)-V_{\rm fin}(M_Z)=\log(4)V_{\rm IR}\)
agree within \(4.4\times10^{-15}\) relative to the tree spin norm.

## Replay

Run from the repository root using Python 3, NumPy, SymPy, mpmath,
gfortran and CMake. Choose a fresh binary128 COLLIER build directory.

```sh
r=tests/checks/leptonic-current-reference
w=tests/results/leptonic-current-reference
mkdir -p "$w"
bash csource/qed_nlo/build-collier-quad.sh "$PWD/../MadGraph" "$PWD/$w/quad"
c="$PWD/$w/quad/COLLIER-1.2.9"
gfortran -O2 -fPIC -shared -I"$c/modules" "$r/../ew-weak-lower-reference/moments.f90" \
  "$r/../exchange-pair-reference/pole.f90" -L"$c" -lcollier -Wl,-rpath,"$c" \
  -o "$w/ew-weak-lower-reference.so"
gfortran -O2 -fPIC -shared -I"$c/modules" "$r/../ew-ww-current-reference/moments.f90" \
  -L"$c" -lcollier -Wl,-rpath,"$c" -o "$w/ew-ww-current-reference.so"
VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \
  python3 -B "$r/leptons.py" "$w" "$w/reference.csv"
cmp "$r/reference.csv" "$w/reference.csv"
```

The last command checks exact replay on the same platform.
Rounding can differ across systems.
