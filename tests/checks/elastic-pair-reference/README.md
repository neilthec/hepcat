# Charged-lepton elastic scattering

[elastic.py](elastic.py) checks \(\ell^-\ell^+\to\ell^-\ell^+\)
for each charged lepton of model 1. The independently computed
Feynman amplitudes retain all fermion masses, including their Yukawa
couplings. We use two-component spinors, the unitary-gauge massive
vectors, real on-shell shifts, Thomson charge, diagonal flavor
mixing and zero widths. The integrals use COLLIER.
No HEPCAT or MadLoop amplitudes enter the calculation.

[reference.csv](reference.csv) contains 192 signed results at
\((\sqrt s,\cos\theta)=(500,0.4),(800,-0.27)\) with
\(\mu=M_Z,2M_Z\), in GeV. The labels, spin phases, pole normalization
and [unsubtracted columns](bare.csv) are those of the
[distinct charged-pair calculation](../charged-pair-full-reference/).
The incident negative lepton travels along \(+z\). The outgoing
negative lepton has positive \(x\) component in the scattering plane.
To form the averaged interference multiply by twice the conjugate
tree, sum over all spin choices and divide by four. No real radiation
has been added.

## Crossing

The incident momenta are \(p_1,p_2\), the final momenta \(p_3,p_4\).
The distinct-pair computation with equal masses gives the direct
annihilation contribution. For the second contraction we cross legs
two and three and use the external spinors before any spin projections.
The exchange sign gives \(B=B_s-B_t,\ V=V_s-V_t\).

For \(P=p_1-p_3,\ t=P^2<0\), the two open lines are \((p_3,p_1)\)
and \((-p_2,-p_4)\), in row and column order. On the first line we
boost to the rest frame of \(p_1+p_3\). Let \(\mathbf n\) point along
its spatial sum and write \(E=\sqrt{s}/2\),
\(E'=\sqrt{m^2-t/4}\), \(\cosh\eta=E/E'\). The left spinor transforms
with \(\cosh(\eta/2)+\mathbf n\cdot\boldsymbol\sigma\sinh(\eta/2)\)
and the right spinor with its inverse. The second line uses
\(-\eta\). We retain the original spin labels. The tensor integrals
receive the signed invariant \(t\), with \(\sqrt{-t}\) used solely
as the scale of polynomial probes. We rotate and boost the resulting
vector components back before contraction. The scalar requires no
such transformation. The code also checks that this operation
reproduces each direct unboosted tree current.

For a current pair \(J,K\), write
\(L=(J\cdot P)(K\cdot P)/t,\ T=J\cdot K-L\).
The Z exchange is \(T/(t-M_Z^2)-L/M_Z^2\) and the photon exchange
is \(T/t\). The two mixed insertions use the transverse part.
In the spacelike two-point functions all parameter logarithms
are real, including those of the massless neutrinos. Mass
counterterms use the corresponding real timelike pole values.

Both external orders have all 18 neutral box assignments and the
allowed WW assignment. At a crossed longitudinal endpoint we
reverse the contracted momentum. The crossed box invariants are
\((m^2,m^2,m^2,m^2,t,s)\) or \((m^2,m^2,m^2,m^2,t,u)\).
We repeat with both loop routings and two orientations of the
Breit transverse axes. The rotation, routing, UV, soft pole and
scale checks agree within \(1.87\times10^{-15}\) relative to
the tree spin norm. The soft test includes both timelike phases
and the interference of all four external charges.

## Replay

Run from the repository root using Python 3, NumPy, SymPy, mpmath,
gfortran and CMake. Choose a fresh binary128 COLLIER build directory.

```sh
r=tests/checks/elastic-pair-reference
w=tests/results/elastic-pair-reference
mkdir -p "$w"
bash csource/qed_nlo/build-collier-quad.sh "$PWD/../MadGraph" "$PWD/$w/quad"
c="$PWD/$w/quad/COLLIER-1.2.9"
gfortran -O2 -fPIC -shared -I"$c/modules" "$r/../ew-weak-lower-reference/moments.f90" \
  "$r/../exchange-pair-reference/pole.f90" -L"$c" -lcollier -Wl,-rpath,"$c" \
  -o "$w/ew-weak-lower-reference.so"
gfortran -O2 -fPIC -shared -I"$c/modules" "$r/../ew-ww-current-reference/moments.f90" \
  -L"$c" -lcollier -Wl,-rpath,"$c" -o "$w/ew-ww-current-reference.so"
VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \
  python3 -B "$r/elastic.py" "$w" "$w"
cmp "$r/reference.csv" "$w/reference.csv"
cmp "$r/bare.csv" "$w/bare.csv"
```

The last two commands check exact replay on the same platform.
Rounding can differ across systems.
