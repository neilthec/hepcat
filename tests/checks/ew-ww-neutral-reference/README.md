# Signed check of the incoming neutral vertex in W pair production

[neutral.py](neutral.py) computes the unrenormalized proper one-loop
vertex on the incoming lepton line of $e^-e^+\to W^-W^+$ with the
exchanged photon, Z or Higgs attached to the W pair. It uses Feynman
rules in two-component spinors only for this validation. It reads
the parameters of model 1 without loading HEPCAT. Both calculations
use COLLIER. The [separate MadLoop test](../ew-ww-neutral-madloop)
checks the projected interference with an independent integral reduction.

[reference.csv](reference.csv) has 648 rows. We use the
[W pair benchmark](../ew-ww-reference/reference.py) spinors, external
momenta and zero-width masses. The labels $e$ and $x$ denote the model
electron and a test lepton with both its mass and Yukawa mass set to
35 GeV. Each of the energies 400, 500 and 750 GeV is paired with each
of $\cos\theta=-0.64,0.3,0.79$. The angle is from the electron to the
$W^-$. The four integers are twice the helicities in physical order
$e^-,e^+,W^-,W^+$. We give the signed full Born amplitude and the
following groups of proper vertices. All entries omit the common $i$.

| Column prefix | Particles in the triangle |
| --- | --- |
| `fermion` | $eeZ$, $eeh$, $\nu_e\nu_e W$ |
| `boson` | $\nu_e WW$, $eZZ$, $ehh$, $eZh$ and $ehZ$ |
| `photon` | $ee\gamma$ |

The `dual` columns keep the metric contraction of vector lines and
four-dimensional numerator products, with physical species only. The
`full` columns retain the longitudinal terms of massive vectors in
unitary gauge and continue internal contractions to $D=4-2\epsilon$.
The external spinors remain four-dimensional. The two calculations
are alternatives. They must never be added. We use $\mu=M_Z$ and
give UV residues, finite real and imaginary parts, and, for the photon,
both components of the single infrared pole. The signed amplitudes
include $1/(16\pi^2)$. They contain no spin averages, flux, counterterms
or other virtual corrections.

## Sources and moment integrals

For outgoing $W^-(Q)$ and $W^+(R)$ let $X,Y$ be their polarization
components in this reference calculation. The vector source is

$$
 J=(X\cdot Y)(Q-R)+2(X\cdot R)Y-2(Y\cdot Q)X .
$$

Equal W masses and transversality imply $(Q+R)\cdot J=0$, so $J^0=0$
in the center-of-mass frame. We integrate the coefficients of the three
spatial components and $X\cdot Y$ once at each energy and lepton
mass. They multiply the external polarization products for every angle
and spin. The factors on the exchanged photon, Z and Higgs are
$e/s$, $g c_W/(s-M_Z^2)$ and $g M_W/(s-M_h^2)$, respectively.

In the two-fermion triangles let $p,q$ follow the fermion arrow and
$k$ be the loop boson momentum. The [two-component vertex
rules](../ew-weak-vertex-reference) divide the longitudinal numerator
at each end by the adjoining fermion denominator. The affine parts
give a triangle, a single quotient gives a bubble and the double
quotient gives a tadpole. At two arbitrary loop momenta we compare
the recombined numerator with the original spinor product before
integration. For the vector and scalar parts of the triangle the UV
factors are $[(D-2)/2]^n$ and $(D/4)^n$. Here $n=2$ on the outer
metric and $n=1$ for a scalar or longitudinal remainder. The finite
change is the value at $D=3$ minus that at $D=5$.

As an independent check on the two massive vector triangles we keep
all powers of $k$ and integrate the original rank-four numerator. We
obtain each affine link by evaluating it at zero and at four basis
momenta. The [Cartesian moment calculation](../ew-ww-current-reference)
continues the transverse angular average and the direct metric around
the spinor product. The largest absolute difference with division before
integration is below $7.6\times10^{-16}$ in the signed amplitudes.

The [two-boson reference](../ew-boson-vertex-reference) integrates
the full polynomial through rank six. Moving the loop origin from
the fermion to the first boson and rotating the transverse axes changes
any signed coefficient by less than $5.8\times10^{-14}$.

## Photon identities

Let $V$ be the sum of the photon and Z Born amplitudes and $H$ the
Higgs Born amplitude. The neutrino exchange enters the total Born
amplitude for the interference but does not enter these identities.
Write $K=e^2/(16\pi^2)$ and $\cosh\chi=s/(2m_e^2)-1$. The script
checks at every spin that

$$
\begin{aligned}
 {\cal M}_{\rm UV} &= K(V+4H), \\
 {\cal M}_{\rm IR} &= 2K(\chi-i\pi)\coth\chi\,(V+H), \\
 {\cal M}_{\rm full,fin}-{\cal M}_{\rm dual,fin}
 &= -K(2V+4H).
\end{aligned}
$$

We vary the single infrared pole in the integral library to extract
its complex coefficient. In the MadLoop convention the single pole
contains the sum of the UV and IR residues. For comparison with
MadLoop multiply each `dual` amplitude by twice the conjugate of
the complete Born amplitude.

## Reproduction

Use Python 3 with NumPy, SymPy and mpmath, GNU Fortran, and a
113-bit COLLIER build. Adjust the MadGraph path if necessary and run
from the repository root.

```sh
r=tests/checks/ew-ww-neutral-reference
b=tests/results/ew-ww-neutral-ref
mkdir -p "$b"
bash csource/qed_nlo/build-collier-quad.sh "$PWD/../MadGraph" "$PWD/$b/quad"
c="$PWD/$b/quad/COLLIER-1.2.9"
gfortran -O2 -fPIC -shared -I"$c/modules" tests/checks/ew-ww-current-reference/moments.f90 \
  -L"$c" -lcollier -Wl,-rpath,"$c" -o "$b/moments.so"
VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \
  python3 -B "$r/neutral.py" "$b/moments.so" "$b/test.csv"
cmp "$r/reference.csv" "$b/test.csv"
```

The external spinors and final contractions use binary64, so allow for
last-digit changes between platforms.
