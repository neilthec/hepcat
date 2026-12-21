# Static charged currents at nonzero complex null momentum

These tests extend the [threshold adapter](../threshold-madloop/) to the
full electromagnetic vertex of each of the nine massive charged fermions,
the electroweak part of the six massive quark color currents, and the W
electromagnetic vertex. The remaining virtual gluon contribution to the
color current is in [static.csv](../threshold-madloop/static.csv).
The two scales are $M_Z$ and $2M_Z$. The amplitudes use the actual
model 1 masses, real on-shell parameter and field shifts, diagonal mixing
and zero widths. We keep virtual electromagnetic and strong corrections
separate.

[static_null.py](static_null.py) supplies complex wave functions to
the generated MadLoop Born, rational and polynomial routines. It reads
no HEPCAT value or stored amplitude. The private UFO, the color
projection and the analytic triangle and bubble moments use the
[threshold conventions](../threshold-madloop/README.md). A model
generation is exchanged as a complete doublet, moving both pole masses
and the corresponding Yukawa inputs. A single generation of massless
neutrinos is equivalent to any other. The three-generation W test uses
the original mass assignment.

There is no real nonzero on-shell photon momentum at this vertex.
The comparison tests the generated numerators with an independent
reduction at the pole. It does not test a Monte Carlo rate or the
native reduction of a degenerate Gram determinant. The earlier
[spacelike photon](../static-madloop/), [color](../static-gluon-madloop/)
and [W](../static-ww-madloop/) scans remain distinct checks.

## Reduction at the pole

For $D=a+(b-a-s)y+sy^2-i0$, let $r_\pm$ be the roots without
the prescription. For the real roots we use
\[
 L_0(r_\pm)=\log\left|\frac{1-r_\pm}{r_\pm}\right|
 \ \pm i\pi\,{\bf1}_{0<r_\pm<1},\qquad
 L_n(r)=\frac1n+rL_{n-1}(r).
\]
For a complex root evaluate $\log(1-r)-\log(-r)$ directly.
The $y^n/D$ moment is the difference of the two $L_n$ divided
by $s(r_+-r_-)$. For the logarithmic moment integrate by parts
and include $+i\pi$ on the negative interval of $D$. The simple
neutrino endpoint at $y=1$ always appears with an extra $1-y$
from integrating the second parameter. The common divergent
endpoint logarithm cancels before evaluation. A repeated massless
endpoint instead uses the dimensionally regulated power integral
of the threshold test. The loop polynomial check uses binary128,
and its moment contraction is evaluated with 100 decimal digits
to accommodate small charged masses.

## Fermion projections

[fermions.csv](fermions.csv) contains 42 rows. The normalizations
are $eQ$ for the photon and $g_sT^a$ for the color current.
The incoming and outgoing fermion are on their mass shells at
$p=(m,-\boldsymbol q/2)$ and $p'=(m,\boldsymbol q/2)$ with
$\boldsymbol q=(m,im,0)$. Use
$X=\boldsymbol\sigma\cdot\boldsymbol q/(4m)$, $X^2=0$, and
the two-component waves $\sqrt m(1+X,1-X)$ for the incoming
column and the analytic outgoing row. In units of $2m$ times the
current normalization the charge multiplies the temporal identity.
The $z$ projection has $F_1+F_2$ in its upper off-diagonal entry
and the odd chiral coefficient with opposite signs on the diagonal.
The replacement by $q/m$ is sensitive to twice that odd coefficient.
All twelve entries per row are checked. A real external shift
alone need not remove the imaginary chiral term for the unstable top.

The columns uv, ir and finite give the proper parity-even $F_1$
in the ordinary Feynman prescription. The rational term r2 is
already included. The odd term and the real odd counterterm are
retained separately. The remaining magnetic columns separate the
photon, Z, Higgs, photon on the W, insertion on the weak partner
and virtual gluon. The charged scalar terms are included with
the W terms. We subtract the two spin projections separately in
each denominator group. This resolves even the electron Higgs
term, about $2.03\,10^{-23}$. No tree-proportional subtraction can
affect this magnetic difference.

### Comparing the charge prescriptions

We first check the raw amplitudes with the independent Feynman-gauge
pole residues and mixing from the [massive decay tests](../charged-decay-madloop/).
Put
$\delta_F=(\delta Z_L^F+\delta Z_R^F)/2$ for the mean field shift,
and similarly $\delta_U$ for the physical vector sum. Use the
[open-line two-point calculation](../ew-pair-weak-reference/shifts.py)
for their difference. With $z_A=\delta Z_{ZA}/2$, the photon
field and charge shifts combine with the left Z coupling to give
$T_3 z_A/(Q s_Wc_W)$ on the left and zero on the right. Thus the
conversion of the proper parity-even charge is
\[
 F_1^U-F_1^F=\delta_F-\delta_U+
 \begin{cases}
 T_3 z_A/(2Q s_Wc_W),& A,\\
 0,&G .
 \end{cases}
\]
These are the convert columns. No infrared shift is needed.
The odd projection supplies a separate check of the chiral difference.

For the top at $M_Z$ the imaginary part of the proper electroweak
charge is $0.00928329577647$ before the conversion and
$0.0154047589749$ afterwards. This difference comes from the
left-handed residue across the $bW$ cut. The two are recorded so
the phase choice can be checked independently. The color-current
test retains the latter phase. In the electromagnetic test the
real Thomson prescription projects the charge onto its real part.
The magnetic correction retains its complex value in both cases.
An alternative complex pole subtraction would require its own
comparison.

## W projections

[vector.csv](vector.csv) gives 162 signed amplitudes. We use the
[static W spin axes](../static-ww-reference/) and $q=(0,k,ik,0)$
with $k=M_W/2$. The labels t and z are the two independent
polarizations, k is the momentum replacement, and the final two
letters are the two W spin axes. There are 27 projections at each
scale for each of the boson, fermion and full results.

MadLoop supplies 48 loops, 31 denominator groups and 13 local
terms. The first ten groups and first local term are bosonic. The
rest are fermionic, including the zero off-diagonal CKM entries.
For the full amplitude the relative shift is
\[
 \delta e/e+\delta Z_{AA}/2+\delta Z_{WW}
 +\frac{c_W}{s_W}\frac{\delta Z_{ZA}}2 .
\]
The fermion part equals the closed-fermion contribution to
$\delta Z_{WW}$. The boson part is the difference. Each row retains
the tree, the proper UV and IR poles, the finite term including r2,
the three external shifts and the final finite correction. The
two vector prescriptions need only agree after adding the shifts.
Closed fermions are checked also before adding the shifts. Keeping
the absolute projection tests the common W phase, which the earlier
spacelike moment ratios removed. For example, the tzz projection
divided by $-2eM_W$ gives $\delta F_1=0.0260794647285\,i$.

## Replay

Set the MG5 and UFO paths as in the [MadLoop instructions](../sm-loop-madloop/README.md).
Use a new private directory for this scan.

~~~sh
root="$PWD"
work=$(mktemp -d "$root/tests/results/static-null.XXXXXX")
cd "$work"
x="$root/tests/checks/static-null-madloop"
python3 -B "$x/static_null.py" "$MG5" "$UFO"
for file in vector fermions; do
  cmp "$file.csv" "$x/$file.csv"
done
~~~

Use --reuse for the eight existing process directories or --replay
to reduce the raw logs. Byte comparisons assume identical arithmetic
and compiler settings. [check.cpp](check.cpp) compares HEPCAT with
the two tables, including the individual magnetic contributions.
