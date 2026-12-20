# Feynman check of the weak vertex with two internal bosons

This test evaluates the signed one-loop vertex on each line of
$e^-e^+\to t\bar t,b\bar b,\mu^-\mu^+$. The independent
[two-component Feynman calculation](../ew-weak-box-reference/README.md)
supplies the external spinors and fermion interactions. The
[other weak vertex test](../ew-weak-vertex-reference/README.md)
supplies the neutral exchange with the second pair. The script reads
numerical inputs from model 1 and uses no HEPCAT amplitude or library.
The two calculations share COLLIER for the integrals.
[MadLoop](../ew-boson-vertex-madloop/README.md) supplies an independent
integral reduction for the first projection below.

## Signed amplitudes

Each of the 576 rows of `reference.csv` gives one helicity assignment
with the signs ordered by electron, positron, final fermion and final
antifermion. The incident and outgoing vertices are separate. The
neutral sector includes $ZZ$ and $hh$ joined to a Higgs, and both
orderings of $Zh$ joined to a Z. The charged sector includes $W^+W^-$
joined to a photon, Z or Higgs, with the weak partner of the external
fermion on the internal line. Every result includes $1/(16\pi^2)$ for
one matching color, with the overall $i$ removed. The three entries
are the UV residue and the real and imaginary finite parts at $\mu=M_Z$.

* `dual` keeps the metric term of each vector product and the Higgs
  couplings. All numerator contractions are four-dimensional, with
  dimensionally regulated integrals. This is the subset compared with
  MadLoop. Goldstone exchange and local $R_2$ terms are excluded.
* `continued` includes the longitudinal products on both internal
  vectors and on the exchanged Z, with the internal contractions
  continued to $D=4-2\epsilon$. For example, in the pair rest frame
  the temporal component of the exchanged Z acquires the factor
  $1-s/M_Z^2$ on either line. These are the unrenormalized unitary-gauge
  vertex diagrams. Neither set is a physical correction on its own.

Energies and masses are in GeV. The cosine is between the electron
and final fermion with azimuth zero. The widths vanish and the quark
mixing matrix is the identity. The ordinary model masses are retained.
The second sample sets both electron and electron Yukawa masses to
35 GeV to make mass-suppressed terms easier to resolve.

## Direct tensor calculation

Let $p,q$ be the momenta along the external fermion line in the order
of the two vertices, with crossing signs included. Take $k$ along the
internal fermion. The three momenta leaving the central interaction
are $p-k,k-q,q-p$. Each massive vector of momentum $x$ contributes
the metric and the negative product of its two momenta divided by
$M^2$. The code multiplies the two products, the spinor chain and
the central coupling directly, keeping terms through degree six in $k$.
It integrates these polynomials against Cartesian triangle moments
without canceling or shifting any denominator into a lower-point
integral.

In the rest frame of the pair choose the spatial axis along the fermion.
The denominators depend on the transverse components only through
their squared length $\rho^2$. From one Cartesian component $k_x$,
rotational invariance gives

$$
 \langle \rho^{2n}\rangle =
 \prod_{j=0}^{n-1} \frac{D-2+2j}{1+2j}\,
 \langle k_x^{2n}\rangle .
$$

After the internal contractions, even terms contain at most one
directional pair of transverse components beyond powers of $\rho^2$.
One component must be along the transverse spectator current. Its
parallel and perpendicular samples therefore have weights $1/(D-2)$
and $1-1/(D-2)$. For temporal, longitudinal or scalar spectators
the two transverse directions are equivalent. A direct metric
contraction of the two vector ends gives $D$ around the internal mass
and $2-D$ around its momentum. For the continued result, the term
linear in $\epsilon$ of each weight or contraction multiplies the
UV residue and contributes to the finite part. All external spinors
remain two-component spinors.

The script repeats the calculation with the origin of the loop momentum
on the first boson and the two transverse axes rotated. The largest
absolute change over both projections was $1.36\times10^{-15}$.
On the shared MadLoop samples, the UV and complex finite parts of the
dual interference agreed within $7.0\times10^{-17}$ of the spin-averaged
Born square over 30 averages and $2.0\times10^{-16}$ over 160 fixed
helicities. This cross-check uses the complete Born amplitude.

## Reproduction

Use Python 3, NumPy and GNU Fortran. Set `MG5` to the absolute path of
MG5_aMC 3.8.1 with `vendor/collier.tar.gz`. From the repository root run

```sh
ref=tests/checks/ew-boson-vertex-reference
work="$PWD/tests/results/boson-vertex-ref"
bash csource/qed_nlo/build-collier-quad.sh "$MG5" "$work/quad"
col="$work/quad/COLLIER-1.2.9"
gfortran -O2 -fPIC -shared -I"$col/modules" "$ref/moments.f90" \
    -L"$col" -lcollier -Wl,-rpath,"$col" -o "$work/moments.so"
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 \
    python3 "$ref/bosons.py" "$work/moments.so" "$work/reference.csv"
```

The integral library uses a 113-bit significand. The tensor components
returned to Python and the external contractions use binary64. Final
digits can vary by platform.
