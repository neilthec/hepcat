# Three external gluons and a neutral boson

[gluon_current.py](gluon_current.py) computes independent
two-component Feynman amplitudes for \(gg\to g\gamma,gZ,gh\).
Each process is loop induced. We use all six quark masses, the
model-1 couplings, zero widths, and \(\mu=M_Z\). No HEPCAT or
MadLoop amplitude enters the calculation.

## Reading the files

[reference.csv](reference.csv) gives the linear polarizations, and
[circular.csv](circular.csv) gives twice the physical helicities.
The [axes and phases](../gluon-boson-reference/) are shared. The
outgoing gluon is leg three. The grid \((\sqrt s,\cos\theta)\) is
\((300,0.3),(500,-0.4),(800,0.27)\) in GeV.

For external adjoint colors \(a,b,c\) in that order, we write
\[
 \mathcal M^{abc}=d^{abc}D+f^{abc}F,\qquad
 \sum_{abc}|\mathcal M^{abc}|^2
 =\frac{40}{3}|D|^2+24|F|^2 .
\]
Both tensors are real. All factors of \(i\) are in the signed
complex coefficients. The final box and triangle columns of the
linear table give the two contributions to \(F\). All of \(D\)
comes from the boxes. The square column is the color sum at fixed
spin. To average, sum it over spins and divide by \(4\cdot64\).

## Color orientation and triangle signs

Use the [closed spinor products](../gluon-boson-reference/bosons.py)
for each of the six cyclic orders, including the local rank-four
term. The quark arrow visiting gluons \(1,2,3\) gives the ordered
matrix product \(T^c T^b T^a\), with trace \((d^{abc}-i f^{abc})/4\).
Visiting \(1,3,2\) changes the sign of the antisymmetric term.
Consequently the two orientations of the vector coupling add in
\(D\), whereas the axial or scalar coupling adds in \(F\).

For each cyclic choice of gluons \(i,j,k\), take \(Q=p_i+p_j\)
with incoming momenta. The polarization at the virtual end of
the triangle is
\[
 J_{ij}=
 \frac{(e_i\cdot e_j)(p_i-p_j)
  +e_j\,e_i\cdot(p_i+2p_j)-e_i\,e_j\cdot(2p_i+p_j)}
 {Q^2}.
\]
We evaluate both orientations of the triangle with polarizations
\(J_{ij},e_k,e_4\), suppressing \(e_4\) for the scalar. The common
factor in \(F\) is \(-i g_s^3 T_R/(16\pi^2)\).
Replacing \(e_i\) by \(p_i\) gives
\(J_{ij}=e_j-Q(p_i\cdot e_j)/Q^2\) for a transverse \(e_j\).
The commutator of the two neighboring generators in the corresponding
box accounts for the opposite sign. The two contributions are
individually large in this test for both \(gZ\) and \(gh\).

For a scalar loop vertex the three possible mass insertions give
coefficients \(2,-2,-2\) of \(m\,\ell^2 J_{ij}\cdot e_k\) in the
rank-two trace of one chirality. Multiplication by \((D-4)/4\) and
the UV pole gives \(+m\,J_{ij}\cdot e_k\) per chirality, before
the scalar coupling. For the axial current the mass-independent
local ambiguity cancels between the two members of each complete
weak doublet. The vector triangles cancel by charge conjugation.

## Checks

The script shifts the integration origin by a full link and reverses
the order at the three-gluon vertex. It checks the UV coefficient,
replaces each massless polarization in turn by the corresponding
momentum divided by its energy, and tests the forbidden color
coefficients of \(g\gamma\) and \(gh\). All residuals were below
\(2.3\times10^{-13}\) of the largest ordered term. We retain the
small numerical residuals in the files.

[MadLoop](../gluon-current-madloop/coefficients.csv) uses the
opposite external \(gh\) phase in its UFO conventions. After that
conversion all 144 circular projections in each color agreed to
\(3.6\times10^{-15}\) absolute, or \(1.37\times10^{-13}\) relative
to the largest coefficient at each process and point.

## Replay

Run from the repository root with Python 3, NumPy, mpmath, gfortran
and CMake. The box wrapper initializes the shared COLLIER library
at rank four before the triangle wrapper requests its moments.
Use a fresh binary128 build directory.

~~~sh
r=tests/checks/gluon-current-reference
w=tests/results/gluon-current-reference
mkdir -p "$w"
bash csource/qed_nlo/build-collier-quad.sh "$PWD/../MadGraph" "$PWD/$w/quad"
c="$PWD/$w/quad/COLLIER-1.2.9"
gfortran -O2 -fPIC -shared -I"$c/modules" "$r/../gluon-boson-reference/box.f90" \
  -L"$c" -lcollier -Wl,-rpath,"$c" -o "$w/box.so"
gfortran -O2 -fPIC -shared -I"$c/modules" "$r/../ew-ww-reference/tensor.f90" \
  -L"$c" -lcollier -Wl,-rpath,"$c" -o "$w/triangle.so"
VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \
  python3 -B "$r/gluon_current.py" "$w" "$w"
cmp "$r/reference.csv" "$w/reference.csv"
cmp "$r/circular.csv" "$w/circular.csv"
~~~

The final comparisons check exact replay on the same platform.
Roundoff can differ across builds.

## Forward and backward scattering

With the same two libraries, repeat the antisymmetric coefficient for
the linear xxty polarizations of \(gg\to gZ\) at 500 GeV.

~~~sh
VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \
  python3 -B "$r/gluon_current.py" --forward "$w" "$w"
cmp "$r/forward.csv" "$w/forward.csv"
~~~

The grid has \(1-|\cos\theta|=10^{-4},10^{-6},10^{-8}\). Each
row retains the absolute change under cyclic rerouting of the loop.
At \(10^{-10}\) this change already exceeds \(10^{-6}\) for the
reference amplitude. Those points cannot support the same precision
test. The standard MadLoop grid is unchanged.
