# Independent outgoing W pair vertex check

[The Feynman calculation](outgoing.py) evaluates physical boson triangles
and quartic-cubic bubbles at the outgoing end of photon, Z and Higgs
exchange. It uses the [model 1 beam and polarization spinors](../ew-ww-reference/reference.py)
and two-component products. No HEPCAT amplitude or numerator is read.
The tensor calculation and the native implementation share COLLIER.

## Conventions

The signed amplitude has its common factor of $i$ removed. We take the
masses, Yukawa couplings and weak angle of model 1 with real masses,
zero widths and $\mu=M_Z$. The incident electron label is `e`. For
`x` the electron mass and Yukawa mass are both 35 GeV. The collision
energy is in GeV. The angle is from the electron to the W-. The four
spin entries are twice the physical helicities in the order electron,
positron, W-, W+. The `born` column includes every tree term. The
[648 rows](reference.csv) contain the following five vertex groups.

| Name | Internal particles | Number |
| --- | --- | ---: |
| `photon` | Two W bosons and a photon | 3 |
| `weak` | Two W bosons and a Z or Higgs | 6 |
| `mixed` | One W and two neutral bosons | 4 |
| `pair` | Quartic with both observed W bosons | 5 |
| `single` | Quartic with one observed W boson | 10 |

Each group has a `dual` and a `full` entry. The first uses the metric
alone for the vector lines, including the neutral exchange, and
four-dimensional numerators. Compare twice the Born conjugate times this
entry with [MadLoop](../ew-ww-outgoing-madloop/). The second uses the
unitary-gauge vector products for the massive particles and continues
internal contractions to $D=4-2\epsilon$. These two calculations are
alternatives. Columns `uv`, `re`, `im`, `ir_re` and `ir_im` give the
real UV coefficient, complex finite part and complex IR coefficient,
respectively. No spin average, phase space or flux is included.

## Calculation

Let $p_3,p_4$ be outgoing. The three internal momenta are $k,k+p_3,k-p_4$.
For a bubble the two momenta are $k,k+p$, with $p$ the outgoing momentum
at the cubic interaction. The two identical neutral lines in a bubble
have symmetry factor $1/2$. We keep the full momentum polynomial around
the circuit before taking the trace. Contracting two longitudinal
products at a three-vector vertex reduces its dependence on the common
loop momentum to degree at most one. The highest surviving rank is six.
The calculation tests that any higher coefficients vanish to roundoff.

Use the pair rest frame with $p_3$ along axis 1. The incident vector
source can be timelike, axial along this direction or transverse.
Only the transverse scalar product of two transverse external entries
can survive azimuthal integration. We evaluate those products with the
two directions equal. For a transverse power $2n$ restore the radial
moment from one Cartesian moment with the factor

$$
 \prod_{j=0}^{n-1}\frac{D-2+2j}{1+2j}.
$$

The orbit with loop momentum projected along the distinguished
transverse direction gets weight $1/(D-2)$ and the orthogonal one
gets the remaining weight. The direct trace has at most one free
dimension sum. Its derivative is the difference of the contractions
at five and four basis directions. Include the terms of order
$\epsilon$ from all three factors multiplying the UV residue.
The external states remain four-dimensional throughout.

Rotating the integration origin to the last internal line changes
the signed coefficients by at most $7.03\times10^{-14}$. Only the photon
triangle has an infrared pole. Its full coefficient is
$\alpha(\chi-i\pi)\coth\chi/(2\pi)$ times the sum of the neutral
tree terms, with $\cosh\chi=s/(2M_W^2)-1$. We check this separately
at each spin. This partial correction needs the other virtual terms
and real emission before forming a cross section.

## Reproduction

Use Python 3, NumPy, mpmath, SymPy, GNU Fortran and COLLIER with
113-bit precision. From the repository root set `MG5` to the MG5_aMC
directory containing `vendor/collier.tar.gz` and run

```sh
ref=tests/checks/ew-ww-outgoing-reference
b="$PWD/tests/results/ew-ww-outgoing-ref"
mkdir -p "$b"
bash csource/qed_nlo/build-collier-quad.sh "$MG5" "$b/quad"
c="$b/quad/COLLIER-1.2.9"
gfortran -O2 -fPIC -shared -I"$c/modules" tests/checks/ew-ww-current-reference/moments.f90 \
  -L"$c" -lcollier -Wl,-rpath,"$c" -o "$b/moments.so"
python3 -B "$ref/outgoing.py" "$b/moments.so" "$b/reference.csv"
```
