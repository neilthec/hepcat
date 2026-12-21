# MadLoop at exact null transfer

These tests check **signed pole projections** of independent MadLoop
numerators. None of the fourteen reactions in these tables has a
nondegenerate real three-particle decay with all legs on shell.
Here the external momenta and spinors are complex. We use the real
masses and couplings of model 1, zero widths, diagonal mixing and scales
$M_Z$ and $2 M_Z$.

[threshold.py](threshold.py) uses the [closed-pole driver](../closed-higgs-madloop/)
to generate and compile MG5_aMC 3.8.1 in a private directory. In place
of real momentum inputs we supply the three complex waves to the generated
quadruple-precision routines. These supply the polynomial coefficients,
colors, local $R_2$ terms and, when present, the Born amplitude.
An additional call to the generated polynomial evaluator checks the
component order at a separate complex loop momentum. The generated
coefficients and that check are retained in the working directory.
[check.cpp](check.cpp) is the only part that reads HEPCAT results.

The reduction here is independent. CutTools phase-space sampling does
not apply to these degenerate external momenta. The comparisons do not
test the native MadLoop reduction in these kinematics. No use is made
of an extrapolation, a total rate, or an interference with a vanishing tree.

## Tensor reduction

For the triangle use the generated propagator ordering with momenta
$\ell,\ell+p_1,\ell-p_3$ and squared masses $a,a,b$.
All momenta here are outgoing, $p_1^2=0,\ p_2^2=p_3^2=s$.
The polynomial is evaluated at the shift $L=-xp_1+yp_3$, with
$0\le x\le1-y$, $0\le y\le1$. Put
\[
 D=a+(b-a)y-sy(1-y)-i0 .
\]
The integrand for a Cartesian monomial of rank at most three is
\[
 -\frac{\prod_i L_i}{D}
 +\frac12\sum_{i<j}g_{ij}\prod_{k\ne i,j}L_k
  \left(\Delta_{\rm UV}+\log\frac{\mu^2}{D}\right).
\]
The coefficient of the metric includes the dimension dependence of
the angular average. Bubbles require only ranks zero and one.
For each power $x^u$ multiply by $(1-y)^{u+1}/(u+1)$ and integrate
the remaining powers against $1/D$ and $\log(\mu^2/D)$ by polynomial
division and integration by parts. We use the upper lip $s+i0$.
The loop measure contributes $1/(16\pi^2)$, with the generated
local terms already normalized. Both pole symbols denote
$1/\epsilon-\gamma_E+\log(4\pi)$ in $4-2\epsilon$ dimensions.

## Zero channels

[zeros.csv](zeros.csv) keeps the proper UV and finite projections,
the rational part already included in the finite term, the external
mixing shifts and the largest absolute finite group before cancellation.
The latter is nonzero for every process at both scales.

* For three photons and for one photon and two gluons MadLoop normally
  omits quark triangles by charge conjugation. In a second private model
  only the photon's PDG label is changed. Both quark circulations are
  then present for all six flavors. There are 44 and 12 loop terms,
  respectively. Without a tree the generated color matrix is an outer
  product. We check its rank and fix the initial coefficient to unity
  for the first bosonic term or $-1/2$ for a closed fundamental trace
  with two gluons, stripping $\delta^{ab}$.
* For $AZZ$ and $Ahh$ the 44 terms each use
  $p_2=m(1,1,i,0),\ p_3=m(-1,1,i,0)$.
  The two photon bases are $(1,0,0,\pm1)$, and the replacement
  $(0,1,i,0)$ checks the Ward identity. Each Z uses three spatial
  axes with time component fixed by transversality.
* For each neutrino species we keep the two nonzero spinor components
  and include six generated triangle terms and one $R_2$ term.
  A left-handed row and column annihilate the corresponding momentum
  matrices. The proper charge is nonzero. The independent
  [photon mixing shift](../charged-boson-madloop/boson_pair.py) supplies
  $e\,\delta Z_{ZA}/(4s_Wc_W)$ times the left current. Only the sum
  is compared to zero.

## Three gluons

[triplet.csv](triplet.csv) keeps each of six masses, both complex
branches and all eight helicity signs. The incoming null dyads and
reference spinors coincide with the [two-component trace test](../three-gluon-reference/).
The common angle spinor has scales $1,2,1+i$ on the square branch,
with square spinors $(1,0),(0,z),(-1,-z)$ divided by those scales,
$z=2+i$. Transpose the momenta for the angle branch.
The outgoing momenta passed to the generated routines are their negatives.
Strip $f^{abc}$ using $\sum f^{abc} f^{abc}=24$.
The generated three-vector vertex carries $-i$ relative to the stripped
incoming tree. We multiply the Born, loop and local terms by $i$.
The six equal local quark terms are checked separately against the UV
coefficients. We test each proper quark part, including the finite
equal-helicity terms even when the tree vanishes.

At strictly null kinematics the massless sector is scaleless. We omit
**all** four massless reduction groups and the corresponding local term.
These data cannot resolve how a zero is split into UV and IR poles.
The conserved-current assignment in HEPCAT has independent
[two-point evidence](../gluon-cut-madloop/). A collinear splitting
limit with a nonzero invariant kept during reduction is a separate
calculation.

## Massive quark color current

[static.csv](static.csv) uses the generated pure QCD vertex, setting
the common mass and Yukawa slot to each of the six masses in turn.
Only that flavor occurs internally. Strip $g_s T^a$ and use
$q=(0,m,im,0)$, $p=(m,-\boldsymbol q/2)$,
$p'=(m,\boldsymbol q/2)$. With $X=\boldsymbol\sigma\cdot
\boldsymbol q/(4m)$ the two incoming spin columns are
$\sqrt m(1+X,1-X)$ and the outgoing analytic rows have the same
ordering. $X^2=0$ makes this exact. The temporal diagonal divided
by its Born value gives $F_1$. The off-diagonal spatial projection
along $z$ gives $F_1+F_2$ in the same normalization. We also check
the other entries and the replacement of the polarization by $q/m$.
Local rational terms proportional to the tree drop out of $F_2$.

In the triangle $D=m^2t^2$ with $t=y$ for the two-gluon term and
$t=1-y$ for the Abelian term. Before expanding in $\epsilon$ integrate
each power against $(\mu^2/m^2)^\epsilon t^{-2-2\epsilon}/m^2$.
For $t^j$ this gives $(\mu^2/m^2)^\epsilon/[m^2(j-1-2\epsilon)]$.
Thus $j=1$ supplies a soft pole. The nonzero magnetic IR coefficient
and its finite part are each compared directly, including the sign.
The [spacelike test](../static-gluon-madloop/) omitted this singular
contribution.

The ordinary proper charge in the generated vertex uses the
three-quantum-gluon coupling. Its difference from the conserved
background coupling consists of one internal momentum at either end.
Contracting each with the adjacent two-component spin chain subtracts
the inverse external and internal fermion links. The external inverse
annihilates its spinor and the other cancels the massive denominator.
Both orientations consequently give the Born current times
$\int d^D\ell/[\ell^2(\ell+q)^2]$, with color $C_A/2$ each.
At $q^2=0$ this is a scaleless bubble. With $a_s=g_s^2/(16\pi^2)$
we retain the raw ordinary coefficients and record
\[
 F_{1,\rm ordinary}-F_{1,\rm conserved}
 = a_s C_A(\Delta_{\rm UV}-\Delta_{\rm IR}).
\]
The two separate difference columns are this convention, not an
extracted ultraviolet measurement from a zero integral. The finite
part is unchanged. This projection does not establish finiteness
of the perturbative chromomagnetic moment.

## Reproduction

Use the [MadLoop prerequisites](../sm-loop-madloop/README.md),
gfortran and Python 3 with mpmath and the packages for the linked
validation helpers. Set MG5 and UFO to absolute paths. From the root

~~~sh
root="$PWD"
work=$(mktemp -d "$root/tests/results/threshold.XXXXXX")
cd "$work"
t="$root/tests/checks/threshold-madloop"
python3 -B "$t/threshold.py" "$MG5" "$UFO"
for file in zeros triplet static; do
  cmp "$file.csv" "$t/$file.csv"
done
~~~

Use --reuse to compile again in existing private process directories or
--replay to reread numerator logs. Byte comparisons assume the same
compiler, arithmetic and parameter card precision.
