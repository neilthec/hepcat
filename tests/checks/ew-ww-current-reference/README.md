# Independent charged-current check for W pair production

The file [reference.csv](reference.csv) contains signed complex
amplitudes for the charged-current part of $e^-e^+\to W^-W^+$.
We use a Feynman calculation in two-component spinors. All massive
vector lines in the full check carry both the metric and momentum
terms of the unitary-gauge numerator. We use the metric for the
photon. The program shares COLLIER with HEPCAT for the integrals.
It reads the numerical parameters of model 1 and uses no HEPCAT
coupling routine, spin algebra, amplitude or subtraction.

These terms alone are **not** a physical cross section. In particular,
the virtual correction to neutrino exchange still contains poles.
The full process needs the other exchanges, boxes and real radiation.

## Table conventions

Use the [same external states](../ew-ww-reference/reference.py) as for
the closed fermion loops, with real masses, zero widths, diagonal mixing
and the subtraction scale $\mu=M_Z$. The labels `e` and `x` select
$m_e=0.0005$ and $35$ GeV, respectively. The second mass tests terms
suppressed at small masses. It also changes the electron Yukawa coupling.
Energies are in GeV. The angle is measured between the incident electron
and the outgoing $W^-$. The four integers are twice the helicities of
the electron, positron, $W^-$ and $W^+$ in order. We remove the common
factor of $i$. The `born` column is the signed total tree.

Each vertex entry includes both orientations on the neutrino exchange.
The sector names match the [MadLoop check](../ew-ww-current-madloop/README.md).

| Term | Internal species |
| --- | --- |
| `fermion` | $Z,e,\nu_e$ |
| `charged` | $W,Z,e$ |
| `neutral` | $W,Z,\nu_e$ |
| `scalar` | $W,h,e$ |
| `photon` | $W,\gamma,e$ |
| `self` | $W,e$ and $Z,\nu_e$ on the internal neutrino |
| `external` | Coupling and external residue shifts multiplying the neutrino tree |

* `dual` retains the direct metric in each vector numerator and
  contracts the numerator in four dimensions. For comparison with
  MadLoop, multiply by twice the conjugate of the total tree. The
  comparison uses physical species only and omits local rational
  vertices and counterterms in the MadLoop calculation.
* `full` includes the momentum terms of all massive vector numerators
  and the finite contributions from continuing the loop contractions
  to $D=4-2\epsilon$. The external spinors remain four-dimensional.
* `uv` and `ir` are the coefficients of the UV and infrared poles.
  Only `photon` and `external` have infrared poles here. For MadLoop's
  single pole add `uv` and `ir`. The columns `re` and `im` give the
  finite complex amplitude in the common pole convention. No entry
  includes an initial spin average, flux or phase space.

## Cartesian tensor calculation

Let $q$ and $p$ be the momenta on the left and right along the lepton
arrow at the corrected vertex. The observed W carries $p-q$. For a
triangle with two fermions the internal Z carries $k$, and the fermions
carry $q-k$ and $p-k$. For the other triangles the fermion carries $k$.
The internal bosons carry $q-k$ and $k-p$ out of the central vertex.
We form the unreduced momentum polynomials before integration. In
particular the two massive vector numerators, the three-vector coupling
and the internal fermion together can give six powers of $k$.

For each end choose the spacelike neutrino as axis 1. Choose the time
axis so that $p$ and $q$ have no components along axes 2 and 3. Integrate
monomials in $1,k_0,k_1,k_2$ or $1,k_0,k_1,k_3$ using Cartesian
tensors. For a transverse power $2n$ the factor restoring the radial
moment from one component is

$$
 \prod_{j=0}^{n-1}\frac{D-2+2j}{1+2j}.
$$

Only the observed W can distinguish a transverse direction in the
integrated vertex. Its parallel and perpendicular samples carry
weights $1/(D-2)$ and $1-1/(D-2)$. Direct contractions around
a mass or a momentum also carry $D$ or $2-D$. We retain the linear
terms in $\epsilon$ multiplying UV residues. The photon soft limit has
no such extra trace since the observed W polarization is transverse.
Rotating both transverse axes changes any signed coefficient by
less than $1.1\times 10^{-14}$.

## Subtraction and checks

Use the independent [bosonic shifts](../ew-reference/unitary.py) and
[lepton residue](../ew-pair-weak-reference/shifts.py) in the same
prescription. With $g=e/s_W$ and $B_t$ the neutrino tree, the last
entry is

$$
 B_t(2\,\delta g/g + \delta Z_W + \delta Z_{e,L}).
$$

The internal neutrino field shifts cancel. We exclude the separately
tested closed loops and include the photonic lepton residue. The program
checks the W derivative by a difference quotient below threshold. For
$s=M_W^2(1-\delta)$ the slope of the secant for $B_0(s;M_W^2,0)$
approaches $-\log(\delta)/M_W^2$. We convert this logarithm to the
dimensionally regulated derivative before comparing. We also evaluate the
photonic part of the lepton residue from the on-shell bubble and its
derivative and compare to the closed logarithmic expression.

For $\cosh\chi=p_1\cdot p_3/(m_e M_W)$ with both momenta physical,
the infrared coefficient from the two full photon triangles is
$4 e^2\chi\coth\chi\,B_t/(16\pi^2)$. The residue shifts contribute
$-4 e^2 B_t/(16\pi^2)$. The test varies the single infrared pole
in COLLIER to isolate the first coefficient. For $t=(p_1-p_3)^2$
the residual UV coefficient of all the full terms plus the last
entry agrees at these 648 helicity points with

$$
 \frac{3g^2}{8(16\pi^2)}\frac{t}{M_W^2} B_t .
$$

The largest absolute difference is $6.23\times 10^{-15}$ or less.
The factor of $t$ removes the neutrino pole. We retain the residual
in the table for cancellation against other sectors.

## Why the UV residue has no neutrino pole

Take $p$ on the electron end, $q=p-p_3$ on the neutrino and
$X$ the observed $W^-$ spin matrix. Write $u,v$ for the left and
right electron spinors so that $p u=m v$ and $\bar p v=m u$,
with $m=m_e$. Put $w=M_W^2$, $z=M_Z^2$, $t=q^2$.
For a check independent of the rank-six moment calculation, keep only
the UV terms. The two structures at this end, after removing the
charged coupling and a common $g^2/(16\pi^2)$, are

$$
 \left(A+B\frac{t}{w}+C\frac{m^2}{w}\right)X u
 + F\frac{m}{w}q\bar X v .
$$

For example, in the two-fermion vertex the longitudinal Z numerator
acts on the electron according to

$$
 \overline{p-k}\,k u=-[(p-k)^2-m^2]u-m\bar k v .
$$

The first term cancels the charged denominator. The remaining bubble
contains $k\,\overline{q-k}$ with UV coefficient $t/2-z$. Adding
the direct metric cancels the constant $-z$. For the second term,
combine the right-handed neutral coupling with the left-handed one.
Use $k\,\overline{q-k}=q\,\overline{q-k}-(q-k)^2$ and the triangle
metric UV coefficient $1/4$. This gives the combination
$(m^2 X u-m q\bar X v)/(8w)$.

For a three-vector vertex let $x=q-k$, $y=k-p$,
$P=-x-y$ and $P\cdot X=0$. Contracting the left vector with $x$
in the cyclic three-vector product gives

$$
 T(x,R,X)=(w-y^2)R\cdot X-(x\cdot X)y\cdot R .
$$

The $y^2$ term again leaves a bubble with the $t/2$ coefficient.
For the other contractions use
$\bar k\,y u=(k^2-m^2)u-m(\bar k v-mu)$. If the fermion is
massless, use $k^2$ as its inverse and keep $-m\bar k v$.
The two-boson bubble with squared masses $a,b$ has metric UV
coefficient $(a+b)/4-w/12$. Terms parallel to $P$ drop out.
These reductions give the following coefficients, with
$S=s_W^2$, $c=c_W^2$, $a_0=1/2-S$ and $b_0=13/6-3/(4c)$.

| Vertex | $A$ | $B$ | $C$ | $F$ |
| --- | ---: | ---: | ---: | ---: |
| Two fermions | $0$ | $-a_0/4$ | $1/8$ | $-1/8$ |
| Charged fermion, $WZ$ | $a_0 b_0$ | $a_0/2$ | $-a_0-c/4+1/8$ | $(1/2-2S)/4$ |
| Neutral fermion, $WZ$ | $b_0/2$ | $c/4$ | $1/4$ | $1/8$ |
| Charged fermion, $Wh$ | $0$ | $0$ | $1/8$ | $-1/8$ |
| Charged fermion, $W\gamma$ | $19 S/6$ | $S/2$ | $-S$ | $S/2$ |

The $F$ terms cancel on each end. Multiply the first three columns
by two to include the second end. In units of $g^2 B_t/(16\pi^2)$
the UV coefficients then read

$$
\begin{aligned}
 \text{vertices} &= \frac{17}{6}+2S+
     \left(\frac14-\frac c2\right)\frac{m^2}{w}+\frac{3t}{4w},\\
 \text{neutrino} &= \frac{3m^2}{4w}-\frac{3t}{8w},\\
 \text{external shifts} &= -\frac{17}{6}-2S-
     \left(1-\frac c2\right)\frac{m^2}{w}.
\end{aligned}
$$

Their sum is $3t/(8w)$. The script verifies each row of the
vertex table with both ends attached, the neutrino insertion and
the external shifts separately before checking the sum.

## Reproduction

Use Python 3 with NumPy, SymPy and mpmath, GNU Fortran and the
quadruple-precision COLLIER library. From the checkout root run

```sh
r=tests/checks/ew-ww-current-reference
b=tests/results/ew-ww-current-ref
mkdir -p "$b"
bash csource/qed_nlo/build-collier-quad.sh "$PWD/../MadGraph" "$PWD/$b/quad"
c="$PWD/$b/quad/COLLIER-1.2.9"
gfortran -O2 -fPIC -shared -I"$c/modules" "$r/moments.f90" -L"$c" -lcollier -Wl,-rpath,"$c" -o "$b/moments.so"
python3 -B "$r/current.py" "$b/moments.so" "$b/test.csv"
cmp "$r/reference.csv" "$b/test.csv"
```

Adjust the MadGraph path as needed. Allow for last-digit differences
between systems. Use `--quick` to skip only the transverse rotation.
