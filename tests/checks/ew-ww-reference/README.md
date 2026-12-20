# Signed fermion-loop check for W pair production

This is an independent two-component Feynman calculation for
$e^-e^+\to W^-W^+$. It tests the complete set of one-loop terms with
a closed fermion line and their on-shell subtractions. It uses no HEPCAT
amplitude, tensor reduction or numerical code. The two calculations
share the physical inputs and the integral library COLLIER. A
[separate MadLoop calculation](../ew-ww-madloop/README.md) checks the
interference. Neither reference enters the construction.

## What is tabulated?

All masses, the electric charge and the sine of the weak angle are
from model 1. The scale is $M_Z=M_W/c_W$. Use zero widths, diagonal
quark mixing, three complete generations and massless neutrinos. Treat
the two W bosons as external states with real on-shell residues. The
tables do not include bosonic loops, real photons or W decays.

The 324 rows labeled `e` use the model masses. The 324 rows labeled
`x` replace the electron mass by 35 GeV everywhere, including its
Yukawa coupling, the vacuum polarizations and both triangle orderings.
The larger mass tests contributions suppressed in the physical case.
At 400, 500 and 750 GeV we use $z=\cos\theta=-0.64,0.30,0.79$ relative
to the incident electron and outgoing $W^-$. The four spin labels are
twice the physical helicities in the order $e^-,e^+,W^-,W^+$.

We remove the overall $i$. The Born columns give the signed tree
amplitudes from neutral vectors, neutrino exchange, Higgs exchange
and their sum. The UV columns give the residual complex pole in
the sum. The remaining pairs of columns give the finite one-loop
amplitudes in the same order, with the neutral Goldstone grouped
with the neutral vectors. The last complex number excludes the tree.
These separate contributions specify this particular organization
of the counterterms. Only the full sum is used for a cross section.

For example at 500 GeV and $z=0.30$ with the physical beam, averaging
over initial spins and summing over W helicities gives
$\overline{|B|^2}=0.0661830860233492$ and
$2\overline{B^* V}=0.00670930864719527+0.000668299399250325i$.
Only the real part of the latter enters the virtual cross section.

## Spin and momentum conventions

Write $n=(\sin\theta,0,z)$, $x'=(z,0,-\sin\theta)$, $y=(0,1,0)$,
$E=\sqrt{s}/2$, $k^2=E^2-M_W^2$. For $\eta=+1$ on the $W^-$ and
$-1$ on the $W^+$, the outgoing conjugated polarization coefficients
are $(0,\eta x'-i\lambda y)/\sqrt{2}$ for $\lambda=\pm1$ and
$(k,\eta E n)/M_W$ for $\lambda=0$. The corresponding two-component
matrix is $X=x^0\,1+\mathbf{x}\cdot\boldsymbol{\sigma}$, with
$\bar X$ its adjugate. The beam spinor columns use
$\sqrt{E+|\mathbf p_e|}$ and $m_e/\sqrt{E+|\mathbf p_e|}$
to retain the small component at high energies.

For outgoing momenta $p_3,p_4$ and polarizations $a,b$, the neutral
tree couples to

$$
(p_3-p_4)(a\cdot b)+2(a\cdot p_4)b-2(b\cdot p_3)a .
$$

The other two trees involve
$-g^2 v_L^\dagger b\,\overline{(p_1-p_3)}\,a u_L/(2t)$ and
$(m_e/v)g M_W (v_L^\dagger u_R+v_R^\dagger u_L)
(a\cdot b)/(s-M_h^2)$ with $g=e/s_W$.

## Independent reduction and checks

For the down member of a doublet at the neutral vertex, let
$P=p_3+p_4$, $p=p_3$ and $r=\ell-p$. The three loop momenta
are $\ell,r,\ell-P$. The masses are $m,m',m$. For the upper
member, interchange the W attachments and take $p=p_4$.
For a neutral vector insertion $X$, the left and right traces are

$$
\mathrm{tr}\left[X\,\overline{(\ell-P)}\, b\,\bar r\,a\,\bar\ell\right],
\qquad
m^2\mathrm{tr}\left[\bar X\, b\,\bar r\,a\right] .
$$

At a scalar end one or the other momentum adjacent to $X$ becomes a
mass. Their sum supplies the Higgs coupling, and their difference the
neutral Goldstone coupling. The script integrates these polynomials
with the Cartesian moments of ranks zero through three in COLLIER.
Each metric pair producing a UV pole straddles one vector insertion
in the cyclic trace. Its dimensional factor relative to the
four-dimensional contraction is $(2-D)/(-2)=1-\epsilon$. Thus the
finite answer includes minus the pole coefficient. The script tests
both the photon time projection and $\chi=i\sqrt{s}\,Z_0/M_Z$
after summing complete doublets with their color factors.

The [neutral insertions and mass shifts](../ew-closed-pair-reference/README.md)
follow from the fermion vacuum polarizations. Here the W field shift
also enters. Both external factors together multiply the tree by
$-\mathrm{Re}\,\Sigma'_{W,T}(M_W^2)$. Put $X=x(1-x)$ and
$u=(1-x)m_1^2+x m_2^2$. For each doublet the finite real slope is

$$
\frac{N_c g^2}{16\pi^2}\int_0^1dx
\left[2X\log\frac{M_Z^2}{|u-M_W^2X|}
-X+\frac{M_W^2 X^2}{u-M_W^2 X}\right].
$$

Integrate at the logarithmic roots in separate intervals, taking
principal values for simple poles by partial fractions. The mixing
insertion includes both the photon and Z at the initial end. Compute
all first variations holding the external momenta and polarizations
fixed. The largest absolute residual UV pole in the 648 complex
amplitudes was $2.78\times10^{-17}$.

## Reproducing the check

Use Python 3, NumPy, mpmath and GNU Fortran. From the checkout root
run the following, changing the path to MadGraph if needed.

```sh
r=tests/checks/ew-ww-reference
b=tests/results/ew-ww-ref
mkdir -p "$b"
bash csource/qed_nlo/build-collier-quad.sh "$PWD/../MadGraph" "$PWD/$b/quad"
c="$PWD/$b/quad/COLLIER-1.2.9"
gfortran -O2 -fPIC -shared -I"$c/modules" "$r/tensor.f90" -L"$c" -lcollier -Wl,-rpath,"$c" -o "$b/tensor.so"
python3 -B "$r/reference.py" "$b/tensor.so" "$b/test.csv"
cmp "$r/reference.csv" "$b/test.csv"
```

Allow for ordinary last-digit differences across systems. Adding
`--bare` to the Python command omits both the parameter shifts
and the W residue for comparison to unsubtracted loops. Use a
separate output path for that calculation.
