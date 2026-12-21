# Seven neutral threshold checks

Run `python3 -B tests/checks/threshold-zero-reference/threshold.py` from
the HEPCAT root with NumPy, SymPy and mpmath. Pass a file name to write
the 54 rows of [charge.csv](charge.csv) again. The calculation uses
independent Feynman amplitudes in two-component notation. It imports
the [spinor contractions](../neutral-decay-zero-reference/README.md) and
[linear-gauge two-point integrals](../ew-reference/README.md) from the
validation suite. It imports no HEPCAT solver or selection rule.

## Reversing the charged loop

A vector insertion uses $P(a)=a^0 1+\mathbf a\cdot\boldsymbol\sigma$
on one chirality and its adjugate on the other. A scalar insertion
interchanges chiralities. Between vertices the same chirality selects
the momentum matrix with the opposite placement of indices. A change
of chirality selects $m+iu$ or $m-iu$ with $u$ the orthogonal momentum
magnitude. Terms odd in $u$ drop out. Transposing and reversing the
trace interchanges the spinor contractions. A vector vertex is odd,
a scalar or axial vertex even.

The program forms both traces before adding them. It uses exact
polynomials in the loop momentum and masses at a fixed external test
configuration. The three photon, photon and two gluon, and photon and
two Higgs cases cancel. For two gluons the two orders have the same
color trace, checked for all 64 generator pairs. For two Z bosons the
program leaves their vector and axial couplings symbolic. The only
surviving trace contains one of each.

In the W loops of the neutral electroweak channels we use the massive
spin product including its longitudinal term. The program checks
reversal of the three-point contraction, both spin products at a contact
and the closed products, including the reversal of a single contact
bubble into itself. Interchanging the W ends and reversing the loop
makes each neutral vector cubic odd and leaves the two-vector contact,
Higgs couplings and denominators even. Thus the triangle and bubble
contributions cancel independently. The check includes the orthogonal
loop direction and one further spin direction. Additional directions
contribute linearly in a single closed spin trace.

## The photon and two Z bosons

The mixed vector and axial trace needs a separate calculation. Take
$M_Z=1$ and assign the two Z momenta $p=(1,1,i,0)$ and $r=(-1,1,i,0)$.
Then $K=p+r$ is null and nonzero. For each Z the code takes three
independent transverse dyads. The two photon dyads $(1,0,0,\pm1)$
span the transverse space modulo $K$. Replacing the photon by $K$
also tests the current identity. This gives 18 spin coefficients and
nine longitudinal replacements.

With both orderings of the Z vertices retained, the first ordering has
momenta $k,k-p,k-K$. Shift $k=\ell+ap+bK$, with $a,b\ge0$ and $a+b\le1$.
The denominator after combining is $(\ell^2-\Delta)^3$ with
$\Delta=m^2-a(1-a)-i0$. The second ordering uses $r$ in place of $p$.
Let $N$ be the sum of the two spin traces, $N_0=N(0)$ and

$$
 C=(\partial_t^2-\partial_x^2-\partial_y^2-\partial_z^2)N,\qquad
 E=\partial_u^2N .
$$

Only even radial terms survive. In $D=4-2\epsilon$ the quadratic part
averages to $\ell^2[C-(D-4)E]/(2D)$. After radial integration the
numerator, up to a common factor, becomes

$$
 C L+2E-4N_0/\Delta,\qquad
 L=\Delta_{\rm UV}+\log(\mu^2/\Delta).
$$

The $2E$ piece retains the finite rational term. All three coefficients
are independent of $b$, giving a factor $1-a$. For each spin the code
verifies both coefficients of the identity

$$
 (1-a)(C L+2E-4N_0/\Delta)
 =\frac{d}{da}\left[C(0)a(1-a)^2 L\right].
$$

Four physical and four longitudinal replacements have nonzero terms
before integration. The boundary values vanish for every positive
charged mass. The same prescription on both sides of a logarithmic cut
keeps its absorptive part in this identity. The check concerns on-shell
Z bosons and a transverse photon. A vertex with one virtual leg can be
nonzero.

## Neutrino electric charge

For each massless model 1 neutrino we check the left current coefficient
at zero photon invariant. A magnetic transition would require the
absent opposite chirality. Only the charge coefficient survives at the
photon pole. All internal masses of the proper charged loops are
positive. After factoring the external spinors it suffices to evaluate
the zero-momentum term of the regular vertex. Terms with the photon
momentum squared or a longitudinal photon give no transverse matrix
element here. For a discussion of the proper and mixing contributions
see [Dvornikov and Studenikin](https://arxiv.org/abs/hep-ph/0305206).

Write $L=m_\ell^2$, $W=M_W^2$. Let $I_{ab}$ denote the vacuum integral
with inverse powers $a,b$ of $k^2-L,k^2-W$, respectively, in the usual
scalar $B_0$ normalization. $J_{ab}$ includes $k^2$ in the numerator.
Between spinor ends the angular average of $P(k)\bar P(A)P(k)$ is
$(2-D)k^2 P(A)/D$. Thus the repeated charged lepton contributes
$T=(2-D)J_{21}/D+L I_{21}$. In ordinary Feynman gauge the six
coefficients, in units of $e^3/(32\pi^2 s_W^2)$, are

| Internal fields | Coefficient |
| --- | --- |
| $W\ell\ell$ | $(D-2)T$ |
| $\phi\ell\ell$ | $LT/W$ |
| $\ell WW$ | $4(D-1)J_{12}/D$ |
| $\ell\phi\phi$ | $2LJ_{12}/(DW)$ |
| $\ell W\phi$ | $-L I_{12}$ |
| $\ell\phi W$ | $-L I_{12}$ |

Here $\phi$ denotes the charged scalar in the validation calculation.
For the two W links the momentum difference gives $-2(2-D)/D$ after
closing the vector ends and the other two insertions give $+2$.
Dimension-dependent coefficients multiply the UV poles before finite
terms are extracted.

Integrating the divergence of $k/[(k^2-L)(k^2-W)]$ gives
$2(J_{21}+J_{12})=D I_{11}$. Then $L I_{21}=J_{21}-I_{11}$ gives
$DT=-2J_{12}$. The scalar pair cancels the scalar exchange. The
remaining terms give $2(J_{12}-L I_{12})=2 B_0(0;W,W)$. These
identities are checked as polynomials in $D$.

The [independent AZ reference](../ew-reference/reference.py) evaluates
[Denner Eq. (B.2)](https://arxiv.org/pdf/0709.1075#page=108) with the
HEPCAT photon sign. The charged fermion part is zero at this invariant
by the same angular contraction, with
$(D-2)A_0(L)=2L B_0(0;L,L)$. The mixing term
$e\Sigma_{AZ}(0)/(2s_Wc_W M_Z^2)$ cancels the proper charge.
The separate terms here refer to the linear Feynman gauge. Only their
sum is compared to the physical result.

The script also integrates each proper term by quadrature. It reads the
three different charged lepton masses, $e$, $s_W$, $M_W$ and $m_h$ from
model 1, sets $M_Z=M_W/c_W$ and uses $\mu=M_Z,2M_Z$. The largest UV or
finite remainder divided by the magnitude of the mixing pole coefficient
was $1.93\times10^{-49}$ at 48 digits of working precision. There is no
IR pole in these integrals.

## Scope of a MadLoop comparison

No member of this set has a nondegenerate real three-particle decay
point. For a massive particle of unchanged mass the emitted photon must
have zero energy. Three massless on-shell momenta are collinear and the
invariants vanish. Consequently a direct physical MadLoop rate cannot
check these seven amplitudes. A virtual exchange or a radiative
scattering process can instead probe a limit with other contributions
present. Such tests are distinct from the analytic projections above.
No MadLoop pass is assigned here.
