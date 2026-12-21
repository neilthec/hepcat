# Signed Feynman check of the continued hZZ and hWW vertices

[hvv.py](hvv.py) uses the pole masses of model 1, zero widths,
diagonal quark mixing, the Thomson charge and real on-shell shifts.
The independent Feynman calculation uses two-component spinors,
unitary gauge for the massive vectors and a metric sum for the photon.
It shares COLLIER with HEPCAT. It reads no HEPCAT or MadLoop amplitudes.

Both channels are below the real vector-pair threshold. These entries
test analytic continuations with three pole masses. They do not describe
a physical two-body Higgs width. The invariant scalar integrals use
the causal upper rim. With \(E=M_h/2\) and \(k=i\sqrt{M_V^2-E^2}\), take
\[
 q=(E,k,0,0),\qquad r=(E,-k,0,0),\qquad
 X_L=(k,E,0,0)/M_V,\quad Y_L=(k,-E,0,0)/M_V.
\]
The W pair is ordered \(W^-,W^+\). In TT both polarizations equal
\(x=(0,0,1,0)\). No complex conjugation is applied to \(k\) in the
dual. Omitting the common \(i\), the two tree projections are
\[
 B_{LL}=\frac{M_h^2-2M_V^2}{v},\qquad B_{TT}=-\frac{2M_V^2}{v}.
\]
The independent mixed projections \(Lx,xL,xy,yx\), with
\(y=(0,0,0,1)\), are checked for zero. Rotations about the decay
axis fix the remaining projections.

## Calculation

For the boson loops the first internal line lies between the observed
vectors. The [vector sums and coupling rules](../ew-ww-outgoing-reference/)
are applied to all the following products. Factors of one half in
the table account for interchangeable internal lines.

| Vertex | Triangles | Bubbles with cubic h | Bubbles with cubic V |
| --- | --- | --- | --- |
| hZZ | WWW in both orientations, Zhh, hZZ | WW, hh/2 | Zh at either end |
| hWW | photon WW, ZWW, hWW, WZZ, Whh | WW, ZZ/2, hh/2 | Wh at either end |

The \(hhZZ\) coupling uses \(2M_Z^2/v^2\). The polynomial contractions
retain tensor moments through rank six. We continue the transverse
angular factors in \(D-2\) dimensions and calculate the linear dependence
on \(D\) of the closed vector trace by evaluating it in four and five
dimensions. Both terms multiplying the UV pole contribute to the
finite part.

For the fermion loops let \(l\) flow between the vectors, with
\(a=l+q\) and \(b=l-r\) on either side of the Higgs. The first fermion
has mass \(f\) and the other two have mass \(m\). With \(P\) the
two-component momentum matrix and \(\bar P\) its adjugate, the LL
and LR chiral couplings multiply the traces
\[
\begin{aligned}
 &m\,{\rm tr}\!\left[P(Y)\bar P(l)P(X)\{\bar P(a)+\bar P(b)\}\right],\\
 &f\,{\rm tr}\!\left[\bar P(Y)P(X)\{\bar P(a)P(b)+m^2\}\right].
\end{aligned}
\]
Interchanging \(P,\bar P\) gives RR and RL. The two rank-two metric
contractions acquire factors \((2-D)/(-2)\) and \(D/4\), respectively,
before pole subtraction. Each term includes the two chiral couplings,
\(-N_c m/v\) and \(1/(16\pi^2)\). The Z case requires both orientations.
In the W case the doublet member coupled to the Higgs fixes the order.

The [real pole shifts](../charged-decay-reference/) multiply the tree by
\[
 \frac{\delta M_V^2}{M_V^2}-\frac{\delta v}{v}
   +\frac{\delta Z_h}{2}+\delta Z_V.
\]
The script checks UV cancellation separately for the two sectors and
repeats the calculation after reversing \(k\) and moving the loop origin
to the last internal line. For the W pair the virtual photon gives
\[
 V_{\rm IR}=\frac{2 e^2}{16\pi^2}
   [(\phi-\pi)\cot\phi-1]B,\qquad
 \cos\phi=\frac{M_h^2}{2M_W^2}-1,\quad 0<\phi<\pi.
\]
The soft pole vanishes in hZZ. The finite coefficient changes by
\(\log(4)V_{\rm IR}\) between \(\mu=M_Z\) and \(2M_Z\).

## Reading and reproducing the table

[reference.csv](reference.csv) gives the signed amplitudes in GeV.
`proper_` denotes the vertex, `ct_` the real counterterm and `uv,ir,re,im`
the combined UV pole, soft pole and complex finite coefficient.
The poles multiply \(1/\epsilon-\gamma_E+\log(4\pi)\). The tree is
listed once per row for ease of comparison. The `full` entry adds only
the two virtual sectors. At the supplied points the largest absolute
UV, soft, scale and routing residuals are below \(3\,10^{-15}\) GeV.

From the repository root use Python 3 with NumPy, mpmath and SymPy,
gfortran and CMake. Build binary128 COLLIER in a fresh output directory.

```sh
r=tests/checks/closed-hvv-reference
w=tests/results/closed-hvv-reference
mkdir -p "$w"
bash csource/qed_nlo/build-collier-quad.sh "$PWD/../MadGraph" "$PWD/$w/quad"
c="$PWD/$w/quad/COLLIER-1.2.9"
gfortran -O2 -fPIC -shared -I"$c/modules" "$r/moments.f90" \
  -L"$c" -lcollier -Wl,-rpath,"$c" -o "$w/moments.so"
python3 -B "$r/hvv.py" "$w/moments.so" "$w/reference.csv"
cmp "$r/reference.csv" "$w/reference.csv"
```

The final command checks exact replay on the same platform. Last digits
can vary across systems.
