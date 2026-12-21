# Static color current of model-1 quarks

[static.py](static.py) is an independent Feynman test of the
one-loop quark current in an external color field. It uses the
background-field prescription for the gluon, the unitary-gauge
massive-vector sum and real on-shell mass and residue shifts.
Both quark legs are on the real mass shell and all widths vanish.
We use the parameters and partner masses of model 1. This calculation
reads no HEPCAT or MadLoop amplitudes.

The [12 rows](reference.csv) give dimensionless loop coefficients
relative to \(g_s T^a\) at \(\mu=M_Z,2M_Z\). Each pole multiplies
\(\Delta=1/\epsilon-\gamma_E+\log(4\pi)\) in \(D=4-2\epsilon\).
At the two scales the input couplings are held fixed.

* `A,Z,h,W_re,W_im` give the electroweak Pauli coefficient by
  species. Only W exchange has an open cut, for the top.
* `abelian,nonabelian_ir,nonabelian` give the finite part of
  the single-gluon exchange and the IR pole and finite part of
  the three-gluon contribution to the Pauli coefficient. There
  is no UV pole in either Pauli term.
* The last seven fields give the **proper** vector charge correction
  before external residues, QCD followed by electroweak. Each has
  UV, IR and finite entries. The last entry is the imaginary part
  of the electroweak finite term. The shifts cancel both poles
  and all real terms at zero transfer. A real shift leaves the
  imaginary term for the top. This phase depends on the external
  prescription for the unstable state.

The static Pauli coefficient has a nonzero soft pole. Its finite
column by itself is neither an inclusive rate nor an observable
magnetic moment. With no momentum transfer there is no physical
three-body phase-space point for a direct MadLoop comparison.

## Two-component projection

For the QCD validation we use the convention of
[Manohar, Eqs. (22) and (29) through (33)](https://arxiv.org/pdf/hep-ph/9701294#page=9).
The regulator in that paper is twice ours. Expand in momentum
transfer before expanding the dimensionally regulated integrals.
Set \(m=1\) temporarily. The incident and final momenta along
the third axis are \(-q/2,+q/2\). To first order the incident
spin matrices are \(L=1+q\sigma_3/4,\ R=1-q\sigma_3/4\) and
the outgoing matrices are \(L'=R,\ R'=L\). At tree level
\(J^0=2{\bf1},\ J^1=i q\sigma_2\). Thus for any vertex take
\[
 F_1=J^0_{11}/2\big|_{q=0},\qquad
 F_2=\left.\frac{dJ^1_{12}}{dq}\right|_{q=0}-F_1 .
\]
Here the spin matrix indices start at one.

For example, put \(S=({\bf1},\boldsymbol{\sigma})\),
\(\bar S=({\bf1},-\boldsymbol{\sigma})\) and \(U=S\cdot v,\ V=\bar S\cdot v\)
for the quark link \(v\). Its two vector insertions give
\[
 N^{ba}=L'^\dagger\bar S^b(U\bar S^aL+S^aR)
       +R'^\dagger S^b(V S^a R+\bar S^a L).
\]
The adjoint current has an orbital contribution from the trace of
\(N\) and a term \(2q(N^{j3}-N^{3j})\). The direct trace gives
\(2-D\) on the momentum and \(D\) on the mass. The code forms the
analogous two-link product for the Abelian part. It projects both
before integrating.

Let \(u\) be the total Feynman parameter of the massive lines.
In the two-quark graph their combined weight gives the measure \(u\,du\).
In the one-quark graph the measure is \((1-u)\,du\).
The respective projected Pauli numerators are
\(-4u(1-u)\) and \(4u[1-(1-\epsilon)u]\). Multiply by
\(-u^{-2-2\epsilon}\) and integrate over the corresponding measure.
The latter has the endpoint \(\int_0^1u^{-1-2\epsilon}du=-1/(2\epsilon)\).
The loop-momentum squared terms cancel in the Pauli projection.
Their angular contraction in the charge projection gives
\((D-2)^2/(2\epsilon)\) and \((D-2)/\epsilon\) multiplying
\(u^{-2\epsilon}\) with the same measures.

Restoring the masses, put \(a=g_s^2/(16\pi^2)\) and
\(L_m=\log(\mu^2/m^2)\). Including the two color factors we find
\[
 F_{2,\rm ab}=2a(C_F-C_A/2),\qquad
 F_{2,\rm adj}=aC_A(\Delta_{\rm IR}+3+L_m).
\]
The proper QCD charge coefficient is
\(aC_F(\Delta_{\rm UV}+2\Delta_{\rm IR}+4+3L_m)\).
The inverse residue supplies its negative in this external-current
normalization.

## Electroweak terms

For the Pauli projection the [massive-fermion functions](../static-magnetic-reference/)
apply to color-singlet exchange. A gluon can couple to the internal
quark only. For W exchange take the fermion attachment without the
relative electric charge of the partner. We check its Feynman
parameter integral directly against the closed form for a neutral
exchanged boson with unequal quark masses. The charged vector still
has its physical W mass and chiral coupling.

For the charge projection we use the Ward identity on the quark line.
Write \(E\) for the energy in the rest frame and
\(a_f=m_f^2,b=M^2\) for the internal squared masses.
For \(K=\Delta_{\rm UV}+\log[\mu^2/((1-x)a_f+xb-E^2x(1-x)-i0)]\),
let \(B=\int_0^1 K\,dx,\ Q=\int_0^1 xK\,dx\). A massive vector
gives the two structures
\[
 V=(2-D)Q+B+A_0(a_f)/b-(E^2-a_f)(B-Q)/b,\qquad
 S=(D-1)B-A_0(a_f)/b.
\]
For a Higgs use \(V=-Q,\ S=-B\). For left and right couplings
\(g_L,g_R\) the unshifted correction is
\[
 -\frac1{16\pi^2}\left.\frac{d}{dE}
 \left[\frac{g_L^2+g_R^2}{2} E V+g_L g_R m_f S\right]\right|_{E=m}.
\]
We differentiate the integrand. At the top cut we deform \(x\)
in the direction of minus \(i\) times the derivative of the
quadratic, so its imaginary part stays negative. The photon gives
the Abelian charge coefficient with \(g_s^2 C_F\) replaced by
\(e^2 Q_q^2\). The real shifts from the [independent decay residue
calculation](../charged-decay-reference/) cancel these proper
coefficients to within \(4.0\times10^{-25}\) in the table.

## Replay

Run from this directory with Python 3, SymPy and mpmath.

~~~sh
python3 -B static.py | cmp - reference.csv
~~~

The script also checks each UV integral and the change under
\(\mu\to2\mu\). The finite coefficient changes by \(\log 4\)
times the sum of the two pole coefficients.
