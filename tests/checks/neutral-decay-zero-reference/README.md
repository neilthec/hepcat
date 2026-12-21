# Five exact on-shell decay checks

Run `python3 -B tests/checks/neutral-decay-zero-reference/zeros.py`
from the repository root with NumPy and SymPy. The script uses independent
unitary-gauge Feynman numerators, with external spinors and internal
fermion products evaluated as two-by-two matrices. It imports no
HEPCAT function, helicity selector, coefficient or numerical reference.
All polynomial arithmetic is exact over the Gaussian rationals.

We work in the parent rest frame in units of half the parent mass.
Let \(p=(1,0,0,1)\), \(q=(1,0,0,-1)\). Write \(P(a)=a^0\,1+
\mathbf a\cdot\boldsymbol\sigma\), \(\bar P(a)=\operatorname{adj}P(a)\),
and \(a\cdot b=\operatorname{tr}(P(a)\bar P(b))/2\).
All internal masses are arbitrary. A nonzero common normalization can
be removed from a set of integrals whose denominators are identical
after rotations. No cancellation between different masses is assumed.

## Angular integration

For fixed loop energy and longitudinal momentum write
\(k=(t,x,y,z)\). We replace a numerator \(N\) by one fourth of
\[
 N(t,x,y,z)+N(t,-y,x,z)+N(t,-x,-y,z)+N(t,y,-x,z).
\]
This is an exact change of variables in the integral. Each denominator
and the measure are invariant under the four rotations. In a pair of
integrals with the two daughters exchanged we also change variables
\((x,y,z)\to(x,-y,-z)\) in the second. The script checks every
denominator identity as a polynomial. No shift of a divergent loop
integral or limit at a cut is involved. We use a rotation-invariant,
Bose-symmetric prescription such as dimensional regularization.

## The Z decays to two photons or two gluons

For each of the three physical Z spin states and each pair of daughter
helicities we keep the full polarization dyads. Their spatial components
are proportional to \((1,ih_Z,0)\) or \((0,0,1)\) for the Z and to
\((1,-ih_1,0)\) and \((-1,-ih_2,0)\) for the daughters.
The two triangle routings have momenta
\((k,k-p,k-p-q)\) and \((k,k-q,k-p-q)\).

For a closed fermion product take \(V_L=P,\ V_R=\bar P\).
A link \(S_{ii}(k)\) is \(\bar P(k)\) for a left end and \(P(k)\)
for a right end. A link changing chirality is \(m\,1\). For a fixed
Z chirality \(a\), first daughter \(A\) and second daughter \(B\),
we calculate
\[
 \sum_{i,j=L,R}\operatorname{tr}
 [V_a(Z)S_{ai}(k)V_i(A)S_{ij}(k-p)V_j(B)S_{ja}(k-p-q)].
\]
We leave the two mass entries independent, so the cancellation also
holds if they are continued to \(m+iu\) and \(m-iu\) for an orthogonal
loop momentum. Both Z couplings cancel separately. The result applies
to all nine charged flavors for photons and all six quarks for gluons.
The color check contracts the eight fundamental generators in both
orders, giving the same \(\delta^{ab}/2\) after normalization.

The W contribution to two photons contains both triangle orders and
three contact bubbles. We retain the longitudinal momentum products.
For spin dyads \(U,V\) on the charged line and a neutral end \(X\),
the three-point contraction with momenta \(a,b,c=-a-b\) is
\[
 (U\cdot V)(a-b)\cdot X+(V\cdot X)(b-c)\cdot U
                         +(X\cdot U)(c-a)\cdot V.
\]
The four-point contraction with two neutral ends \(X,Y\) is
\[
 2(U\cdot V)(X\cdot Y)-(U\cdot X)(V\cdot Y)-(U\cdot Y)(V\cdot X).
\]
At a link the spin sum is \(M_W^2(U\cdot V)-(U\cdot k)(V\cdot k)\),
with the common \(M_W^{-2}\) suppressed. At the two-photon contact
we rotate the single integral into itself. The two photon-Z contacts
are exchanged. For a dimensional spin sum we align one additional
basis direction with the orthogonal loop component \(u\). Any further
directions propagate independently in the single closed spin trace.
The answer is affine in their number, so the checks with zero and one
further direction suffice.

For each of the two fermion chiralities, the W triangle and both types
of W contact, all twelve raw polarization polynomials have nonzero
terms. The four rotations cancel ten. The remaining two cancel upon
including the reversed order or the rotated copy of the symmetric
contact. The script requires both intermediate counts. A zero inserted
before the contractions would fail the test.

## The Higgs decays to neutrino pairs

Model 1 has only left-handed neutrinos and zero neutrino masses.
For \(h\to\nu_i\bar\nu_i\) the nonvanishing external spinors select
the lower-left entry of the open product. Every other helicity has
a zero end. The two-vector triangle contains \(WW\ell_i\) or
\(ZZ\nu_i\). Between spin dyads \(A,B\) the chain is
\(P(A)\bar P(k)P(B)\). We connect the two vector ends at the Higgs
after contracting the longitudinal products at \(k-p\) and \(k+q\).
The third triangle has \(W\ell_i\ell_i\). The central Yukawa coupling
requires exactly one internal fermion mass, giving the chain
\[
 m_{\ell_i} P(A)
   [\bar P(p-k)+\bar P(-q-k)]P(B)
\]
before the W contraction at \(k\). The three charged partner masses
can be different. The two open polynomials have 46 and 12 monomials,
respectively, in the selected entry.

We check the transformation of **all four entries** under the half-turn
of the loop using \(U=\operatorname{diag}(-i,i)\),
\(N(t,-x,-y,z)=U N(t,x,y,z)U^\dagger\). Both diagonal entries are
unchanged and both off-diagonal entries change sign. Thus the selected
entry integrates to zero. Internal scalar traces, including evanescent
ones, cannot change this transformation of the external spinors.
An external Higgs-Z mixing term projects onto \(P(p+q)\), whose
off-diagonal entries vanish. There is no tree neutrino Yukawa term
to shift.

These tests concern physical on-shell polarizations. They do not set
a general off-shell vertex, a longitudinal divergence or a decay to
massive neutrinos to zero.
