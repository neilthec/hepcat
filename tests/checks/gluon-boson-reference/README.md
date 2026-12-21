# Gluon fusion into two bosons

[bosons.py](bosons.py) evaluates the loop-induced processes with
\(AA,AZ,Ah,Zh,ZZ,W^+W^-,hh\) in the final state using independent
Feynman traces with two-component spinors. We retain the model-1
masses and Yukawa couplings, zero widths and diagonal flavor mixing.
No HEPCAT or MadLoop code supplies the answers. The tensor integrals
use COLLIER.

## Kinematics and amplitudes

[reference.csv](reference.csv) gives 408 complex amplitudes,
including the separate box, Higgs and Z terms. We suppress
\(\delta^{ab}\). There is no Born contribution. We use
\((\sqrt s,\cos\theta)=(300,0.3),(500,-0.4),(800,0.27)\) in GeV,
with \(\mu=M_Z\). The incident gluons travel along \(+z,-z\).
Write \(n=(\sin\theta,0,\cos\theta)\) for the direction of the
first outgoing particle. Both final transverse bases use
\(t=(\cos\theta,0,-\sin\theta)\) and \(y=(0,1,0)\). Each
longitudinal vector has components \((k,E n_i)/M\), with its own
direction \(n_i=n,-n\). The scalar label is h.

[circular.csv](circular.csv) contains the corresponding 408 circular
projections and their color sums \(8|\mathcal M|^2\). Each spin label
is twice the physical helicity. For transverse helicities \(h=\pm1\)
the polarization vectors, multiplied by \(\sqrt2\), are
\[
 -h_1 x-i y,\quad -h_2 x+i y,\quad
 -h_3 t+i y,\quad -h_4 t-i y
\]
where the subscripts here refer to legs and the \(h_i\) are the
undoubled helicities. Sum the squares and divide by \(4\cdot64\)
to average the initial spins and colors. No identical-particle
phase-space factor enters these amplitudes.

For a signed comparison with [MadLoop](../gluon-boson-madloop/),
its trace basis gives \({\rm JAMPL}/2\) in a matching adjoint color.
The neutral-vector couplings of the validation UFO have the opposite
sign relative to the Yukawa coupling used here. Multiply the reduced
UFO amplitude by \(-1\) for \(Zh\). The other nonzero amplitudes have
an even number of external neutral vector bosons.

## Ordered traces

For each of the six cyclic orders the script computes all sixteen
sequences of left and right two-spinors. The four link momenta
are \(\ell+K_j\) with \(K_j\) the cumulative sum of incoming momenta.
For an outgoing \(W^+\) the flavor changes from up to down along
the quark arrow. For an outgoing \(W^-\) it changes from down to up.
The other vertices preserve flavor. In the scalar vertex the spin
projection flips chirality. The vector vertex acts diagonally with
the two chiral couplings. The following link contributes its
two-component momentum matrix or adjugate for unchanged chirality
and its mass for a flip.

Two adjacent products are formed as \(2\times2\) matrix polynomials.
We close their trace using the [Cartesian tensor integrals](box.f90)
through fourth rank. Each trace carries the factor
\(-g_s^2 T_R/(16\pi^2)\), \(T_R=1/2\), in addition to the two
electroweak couplings. Reversing the arrow cancels each ordered
\(Ah\) trace against its partner. The small numerical residuals
are retained in both files.

## Finite rank-four term

Let \(d_{ij}=e_i\cdot e_j\) in cyclic order. For the UV part every
link must supply a momentum. On one chirality the parity-even trace
starts with \({\rm tr}({\bf1})=2\). Expanding by
\(P\bar Q+Q\bar P=2P\cdot Q\), the loop factors are of three types.
Relative to the pole of one Cartesian metric pair at rank four
the angular weights of \((\ell^2)^2\) and
\(\ell^2(\ell\cdot e_i)(\ell\cdot e_j)\) are
\(D(D+2)\) and \((D+2)d_{ij}\). Four external contractions have no
explicit \(D\). The Cartesian pole is \(1/24\) per metric pairing.
The finite correction is therefore \(-1/12\) times the derivative
of these weights at four. For the four-vector trace this gives
\[
 -\tfrac13(3d_{12}d_{34}-5d_{13}d_{24}+3d_{14}d_{23}).
\]
For adjacent and opposite vector pairs with two scalars the terms
are \(4d_{12}/3\) and \(-5d_{13}/3\), respectively. One scalar
cannot close four momentum links. Parity-odd local traces cancel
under exchange of the two gluons. The program derives the three
weights by enumerating trace pairings.

## Lower-point contributions

The [triangle integrals](../gluon-lepton-reference/) include the
complete quark doublets and their absorptive parts. Multiply the
scalar triangle by
\[
 -\frac{2M_V^2 e_3\cdot e_4}{v(s-M_h^2)}
 \quad(VV),\qquad
 \frac{3M_h^2}{v(s-M_h^2)}\quad(hh).
\]
For \(Zh\), multiply the time component of the axial Z triangle
by \(-2e_3^0/v\). Its contraction into the charged-vector pair
vanishes for equal on-shell masses and transverse physical states.
The remaining channels have no neutral cubic coupling to the
relevant triangle.

We repeat the box integrals after moving the loop origin to the
next link. We replace each massless polarization by its momentum
divided by its energy, testing the Ward identity. Relative to
the largest ordered contribution the UV, Ward, \(Ah\) reversal
and rerouting residuals are below \(5.6\times10^{-16}\),
\(6.4\times10^{-14}\), \(3.0\times10^{-15}\) and \(1.12\times10^{-13}\).

## Replay

From the repository root, with Python 3, NumPy, mpmath, SymPy,
GNU Fortran and CMake, choose a fresh binary128 build directory.

~~~sh
r=tests/checks/gluon-boson-reference
w=tests/results/gluon-boson-reference
mkdir -p "$w"
bash csource/qed_nlo/build-collier-quad.sh "$PWD/../MadGraph" "$PWD/$w/quad"
c="$PWD/$w/quad/COLLIER-1.2.9"
gfortran -O2 -fPIC -shared -I"$c/modules" "$r/box.f90" \
  -L"$c" -lcollier -Wl,-rpath,"$c" -o "$w/box.so"
VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \
  python3 -B "$r/bosons.py" "$w/box.so" "$w"
cmp "$r/reference.csv" "$w/reference.csv"
cmp "$r/circular.csv" "$w/circular.csv"
~~~

The final commands check exact replay on the same platform.
Floating-point rounding can differ between systems.
