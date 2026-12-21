# Independent off-shell checks at the model 1 masses

[two.py](two.py) evaluates ordinary two-component Feynman insertions
from [the model inputs](../../../models/vars1.mdl). It uses zero widths,
diagonal quark mixing, $\mu=M_Z$, Thomson charge, and $g_s$ from GG.
The massive vectors use the unitary prescription. The photon and gluon
use the metric. These signed insertions depend on the continuation.
There is no standalone off-shell scattering rate to compare with MadLoop.

[two.csv](two.csv) gives the coefficients of $\Delta_{\rm UV}$,
$\Delta_{\rm IR}$ and the real and imaginary parts of the finite term,
where $\Delta=1/\epsilon-\gamma_E+\log(4\pi)$. The invariant is in
$\mathrm{GeV}^2$ with the $+i0$ prescription. All fields have entries
at $s=-1600,1600,250000$ and on their mass shells. The mixing term
has entries at both $0$ and $M_Z^2$. Derivatives are with respect to $s$.

## Open fermions

We include the three massless neutrinos and all nine charged particles.
For each species the kinetic products are $1-L,1-R$ and the mass
product is $-m-S$. Each sector lists $L,R,S$ and their derivatives,
with the real pole subtractions labeled ZL, ZR and dm. Weak includes
the W, Z and Higgs products. QED and QCD are separate when present.
The full row includes all applicable exchanges.

The reference uses the [independent scalar integrals](../ew-reference/).
For the spinor matrices $q+k=p$, divide $2p\cdot q=s+q^2-k^2$
by the two denominators, with masses squared $a,b$ in that order.
Cancellation of the denominator factors gives the integrated
$q$ as $Qp$, with
\[
 Q=\tfrac12\left[B(s)+(a-b)\frac{B(s)-B(0)}{s}\right].
\]
We take the divided difference before the zero-transfer limit.
The metric contraction gives $(2-D)Q$ on unlike ends and
$D m_{\rm int} B$ on like ends. The massive-vector correction
follows from $k\,{\rm adj}(q)\,k=2(k\cdot q)k-k^2q$.
On a soft shell the factor $D-4$ multiplies both ultraviolet and
infrared pole coefficients before extracting the finite term.
The real pole shifts use the common residue correction
$m^2(L'+R')+2mS'$ and mass subtraction $-m(L+R)/2-S$.

## Vector and scalar insertions

For each of AA, AZ, ZZ, WW, hh the table separates the bosonic and
fermionic contributions and also gives the total. T is the transverse
projection or the Higgs scalar. P is the parallel projection normalized
by $s$. We omit a separate tadpole attachment. The bosonic transverse
calculation uses [unitary.py](../ew-reference/unitary.py).
For the parallel projection write $l=k+p$, $K=k^2$, $L=l^2$ and
$H=KL-(k\cdot l)^2$. At a vector vertex the contraction with $p$
gives $(L-K)I+kk^T-ll^T$. Squaring it and applying the two vector sums
gives
\[
 s N_P=(D-2)(L-K)^2+K^2+L^2-2(k\cdot l)^2
              -L H/a-K H/b .
\]
For an internal photon omit the last term. The mixed vector and
Higgs numerator is $1-(L-K-s)^2/(4sa)$. The same-chirality
fermion trace gives $4X-2k\cdot l$, with
$X=H/[s(D-1)]$ across the transfer and
$X=((L-K)^2-s^2)/(4s)$ along it. Opposite chiralities contribute
$2m_1m_2$. The script reduces these polynomials independently by
cancelling every power of $K-a$ and $L-b$, averaging the remaining
tadpoles and retaining the local $D-4$ terms. In particular, at the
W pole the longitudinal W and photon product has a finite term
from the soft derivative multiplied by $D-4$. The parallel photon
Ward identities are checked before the tables are written.

## Replay

Run from the checkout root with Python 3, mpmath and SymPy.

~~~sh
r=tests/checks/model-two-reference
w=tests/results/model-two-reference
mkdir -p "$w"
python3 -B "$r/two.py" "$w/two.csv"
cmp "$r/two.csv" "$w/two.csv"
~~~

[check.cpp](check.cpp) links to the SM loop library and takes the
model directory followed by the reference CSV. It checks 1,053 open
line coefficients and 228 boson coefficients. Compiling it with
CHECK_SPINAS_TWO against the generated two-point project additionally
replays all 326 full coefficients exposed by the client. The transfer
is built from two null SPINAS particles with the appropriate crossing.
It uses slopes only where the client returns them. The numerical test
scales differences by the larger of one and the reference magnitude.
All projections use the same tolerance of $10^{-12}$. Before integrating,
we cancel opposite radial denominators in the longitudinal spin sum.
For equal fermion masses the nonconserved term is proportional to
$(g_L-g_R)(g'_L-g'_R)$, which also removes the subtraction between
two numerically close contributions when either end is a vector.
The direct calculation and client use these reductions. The independent
table uses the unreduced contractions above.
