# A Feynman check of the massive weak vertex with two internal fermions

The reference evaluates the one-loop correction to either fermion line in
electron-positron annihilation to a top, bottom or muon pair. The internal
fermion emits the exchanged photon, Z or Higgs. A Z or Higgs in the loop
preserves the fermion flavor. A W in the loop changes it to the other
member of the weak doublet.

This script uses only the [independent two-component Feynman rules](../ew-weak-box-reference/README.md)
and [Cartesian tensor integral checks](../ew-weak-lower-reference/README.md).
It reads numerical inputs from model 1. It does not call HEPCAT or read its
output. Both calculations use COLLIER. [MadLoop](../ew-weak-vertex-madloop/README.md)
provides an independent integral reduction for the projection below.

## What the columns mean

Each row gives one neutral or charged contribution for a signed helicity
assignment. The four signs are twice the physical helicities in the order
of electron, positron, final fermion and final antifermion. For each of the
incident and outgoing vertices there are two calculations.

* `projected` gives the Feynman-gauge result with the corresponding scalar
  partners, using four-dimensional numerator contractions. It keeps all
  three denominators and omits local rational and renormalization terms.
* `full` gives the unitary-gauge result for this particular set of vertex
  diagrams in the continuation specified below. This includes the terms
  where one or two fermion denominators cancel. It still has an ultraviolet
  pole and does not give a physical correction on its own.

The three numbers for each result are the UV residue, real finite part and
imaginary finite part at $\mu=M_Z$. They include $1/(16\pi^2)$ for one
matching color, with the overall $i$ removed. The widths vanish and quark
mixing is diagonal. The calculation uses the model masses and a second
set with the electron mass and its Yukawa mass both raised to 35 GeV. The
latter resolves contributions suppressed at the physical mass. The three
energies are 400, 500 and 750 GeV. The cosine is between the incident
electron and final fermion at zero azimuth.

## Division before integration

Let $k$ be the momentum of the massive boson in the loop and $p,q$ the
external momenta along the fermion line, including the crossing signs.
Define $d_L=(p-k)^2-m_f^2$, $d_R=(q-k)^2-m_f^2$, with $m_f$ the
**internal** fermion mass. On each side of the vertex the longitudinal
part of the boson numerator produces a quadratic polynomial in the
adjacent fermion momentum $r$. The coefficient of $(r^0)^2$ gives the
quotient on division by $r^2-m_f^2$. The script checks all quadratic
coefficients and verifies that the affine remainder reproduces the
corresponding scalar partner. The single and double quotients multiply
the original central interaction.

A second division accounts for the longitudinal part of the exchanged Z.
In the pair rest frame the unitary-gauge temporal coefficient is
$1-s/M_Z^2$. After subtracting the Feynman-gauge Z and neutral scalar
partner, the difference at the two projected ends has the form

$$
 d_L(A+B\cdot k)+d_R(C-B\cdot k).
$$

Here $p^0=-q^0$ and the two spatial momenta agree, so
$d_L-d_R=-4p^0 k^0$. The coefficients of $(k^1)^2$ and $k^0$ determine
$A+C$ and $A-C$. The coefficients of $k^0 k^j$ then determine $B$.
The script checks every remaining monomial and compares the recombined
answer with a direct calculation at two off-shell loop momenta for each
polarization, kinematic point and helicity.

Cancel the determinants against the full denominators before contracting
the remaining tensor moments with four-dimensional external spinors.
An additional check computes the central difference by integrating the
original quadratic expression with Cartesian triangle moments. The finite
part of that four-dimensional trace exceeds the reduced result by
$(A+C)/2$, since the UV residue of the triangle metric coefficient is
$1/4$ and the continued trace is in $4-2\epsilon$ dimensions. The
script checks this difference explicitly. The two simultaneous outer
cancellations leave the one-point integral at boson mass $M$ with UV
coefficient $M^2$ and finite part $M^2[1+\log(\mu^2/M^2)]$.

## Reproduction

Use Python 3 with NumPy and GNU Fortran. Set `MG5` to the absolute path
to MG5_aMC 3.8.1 containing `vendor/collier.tar.gz`. The tensor library
uses a 113-bit significand and the spinors and external contractions use
binary64. Run from the repository root.

```sh
ref=tests/checks/ew-weak-vertex-reference
work="$PWD/tests/results/weak-vertex-reference"
bash csource/qed_nlo/build-collier-quad.sh "$MG5" "$work"
col="$work/COLLIER-1.2.9"
gfortran -O2 -fPIC -shared -I"$col/modules" \
    tests/checks/ew-weak-lower-reference/moments.f90 \
    -L"$col" -lcollier -Wl,-rpath,"$col" -o "$work/moments.so"
python3 "$ref/vertex.py" "$work/moments.so" "$work/reference.csv"
```

The table has 576 rows, including all 16 helicities. Final digits can
vary between platforms.

## Finite change from continuing the angular contractions

`rational.csv` gives a separate optional change to the real finite part of
the **full** contribution. Its 576 rows match `reference.csv`, with the
incident and outgoing changes stored separately. This changes the scalar
and vector contractions on the internal spinor line. The external spinors
remain two-component spinors. It is not a comparison to a local counterterm
or to a rational contribution supplied by the MadLoop model.

For a triangle with both outer ends projected let $V$ and $S$ denote the
four-dimensional UV contributions from the central vector and scalar
insertions, respectively. The Cartesian rank-two UV tensor is the metric
times $1/4$. Put $n=2$ for the outer dual-vector contraction and $n=1$
for a scalar or the mass projection of a longitudinal insertion. Continuing
each angular contraction gives the UV polynomial

$$
 F(D)=V\left(\frac{D-2}{2}\right)^n
       +S\left(\frac{D}{4}\right)^n.
$$

Since its degree is at most two, the coefficient of $\epsilon$ in
$F(4-2\epsilon)$ is exactly $F(3)-F(5)$. This is the finite change due
to that UV pole. Only the outer dual-vector contraction leaves an
additional angular factor in the central cancellations. In the notation
above, $d_L$ cancels leaving the momentum $q-k$, and $d_R$ cancels
leaving $p-k$. Evaluating each affine expression at zero remaining
momentum isolates its mass contribution. The tadpole has no such
contraction. With bubble UV residues $B_0=1$ and $B_1=-1/2$, the two
mass terms together give $A+C+B\cdot(q-p)$ and the momentum terms
give $-B\cdot(q-p)/2$. Continuing these scalar and vector factors
therefore gives the extra change $-(A+C)/2$.

There is also a direct check without polynomial division. For each outer
polarization put $U=V+S/2$ and calculate $U_P$ and $U_R$ with the central
exchange projected and unreduced, respectively. In the latter calculation
the script evaluates the original central insertion between the two
fermion numerators at zero loop momentum and at opposite momenta in each
Cartesian direction. Taking second differences isolates each quadratic
coefficient exactly. The difference $U_R-U_P=(A+C)/2$ follows from
the spatial square in the central difference. Thus the total shift
is $-U_P$ for a scalar outer contraction and $-U_P-U_R$ for the outer
dual-vector contraction. The script verifies both identities separately
for every polarization and helicity. No integral library is needed for
this calculation.

```sh
python3 "$ref/rational.py" "$work/rational.csv"
```
