# One-loop decays with charged fermions

MadLoop computes the virtual corrections for all 28 open model-1
three-point channels involving charged fermions. There are 28 electroweak
and 16 QCD exports. Each retains the full vertex, including the native
rational terms. The [driver](decays.py) reads no HEPCAT amplitude or
target value. The [counterterms](decay_shifts.py) use the same masses as
the independently generated loops.

## Phase space and channels

Take the parent at rest and choose the first daughter in the $xz$ plane
with positive $x$ component and $\cos\theta=0.60,-0.27$. Daughter two has
opposite momentum. The scale is $\mu=M_Z,2M_Z$. The tables use twice
the parent spin projection along $+z$ and twice the daughter helicities.
The labels $e,m,l$ denote electron, muon and tau.

| Parent | Daughter order | Channel | Averages | Fixed spins |
|---|---|---|---:|---:|
| $h$ | $f\bar f$ | $e,m,l,u,d,s,c,b$ | [52](h-averaged.csv) | [208](h-helicity.csv) |
| $Z$ | $f\bar f$ | $e,m,l,u,d,s,c,b$ | [52](z-averaged.csv) | [624](z-helicity.csv) |
| $W^+,W^-$ | $\nu_f f^+,f^-\bar\nu_f$ or $u\bar d,d\bar u,c\bar s,s\bar c$ | $e,m,l,u,c$ with parent charge suffix | [56](w-averaged.csv) | [672](w-helicity.csv) |
| $t,\bar t$ | $bW^+,W^-\bar b$ | $t,T$ | [16](t-averaged.csv) | [192](t-helicity.csv) |

For $t,\bar t$ we define the spin axis by the limit of a small
positive longitudinal parent momentum. MG5_aMC 3.8.1 generates
different exactly-at-rest branches of `OXXXXX` and `MP_OXXXXX`
for the incoming antifermion. With spin $-1/2$ and sign of fermion
flow $-1$, the two routines put the nonzero entries in opposite
spin components. A fixed-spin Born square and its virtual
interference can then correspond to opposite parent projections.
The unpolarized call still sums both.

The probe boosts all three momenta along $+z$ with
$\sinh y=p_{z,\rm parent}/m_t=10^{-15}$. This uses a common
spin basis and avoids a significant Wigner rotation of the massive
daughters. Before rounding, the angles above refer to the rest frame.
Comparing this limit to the exact-rest run, the largest change in any
Born spin weight was $8.67\times10^{-16}$ in units of the unpolarized
Born square. The averaged finite interferences changed by less than
$2.71\times10^{-16}$ in the same units. Both checks use the restored
invariants described below. The exactly-at-rest antitop spin rows
failed the soft pole test and are excluded from both sets of tables.

Masses and scales are in GeV. The model-1 input has $e=0.31333$,
$s_W=0.474$, $M_W=80.385$ GeV, $M_Z=M_W/c_W$, $M_h=125$ GeV
and $g_s=1.117$. Use the Thomson charge, unit quark mixing, zero widths
and identical Yukawa and pole mass inputs. All nine charged fermions
retain their model masses. The neutrinos are massless. These on-shell
probes of unstable external particles use real pole masses and residues.

For a Born amplitude $B$ and the one-loop correction $V$, the data give
$|B|^2$ and $2B^*V$ summed over colors and averaged over any initial
color. The separate unpolarized call also sums the outgoing spins
and divides by the number of parent spin states. The columns
`double_pole`, `bare_pole` and `bare_finite` give the real interference
before external subtractions. Add `ct_pole` and `ct_finite` to the last
two to get `single_pole` and `finite`. The real on-shell counterterms
leave `imag_single_pole` and `imaginary` unchanged in this basis.
The [second projection](../gluon-quark-vacuum-madloop/vacuum.py)
reads the imaginary part of both the reduction and the rational sum.
Only the components interfering with the Born amplitude are measured.
The units are GeV$^2$. Real emission and integrated decay widths are
outside this comparison.

## Input matching

The [electroweak UFO](../sm-loop-madloop/README.md) includes stock UV
terms with vanishing light masses. As in the [W pair
check](../ew-ww-full-madloop/README.md), the driver omits these terms
in a private model copy and retains the full bare loops in Feynman
gauge. We use ordinary on-shell shifts evaluated independently of
HEPCAT. The [bosonic terms](../ew-reference/reference.py) supply
mass, field, charge and mixing-angle variations. We add all
[closed fermion doublets](../ew-fermion-pair-madloop/subtraction.py)
and differentiate the corresponding transverse or scalar functions
for the field variations. We use the [massive open-line
shifts](../ew-pair-weak-reference/shifts.py) and the
[neutrino residue](../neutral-massive-madloop/README.md).

Write $D_x=\delta x/x$. A charged external fermion also receives
photon, or for QCD gluon, contributions. With
$K=e^2 Q_f^2/(16\pi^2)$ or $K=C_F g_s^2/(16\pi^2)$ and
$L=\log(\mu^2/m_f^2)$, these are

$$
 D_{m_f}=-K(3\Delta_{\rm UV}+4+3L),\qquad
 \delta Z_{f L,R}=-K(\Delta_{\rm UV}+2\Delta_{\rm IR}+4+3L).
$$

For the Higgs and charged current decays the variations multiply
the Born amplitude directly,

$$
 \frac{\delta B_h}{B_h}
 =D_{m_f}-D_v+\frac12(\delta Z_{HH}+\delta Z_{fL}+\delta Z_{fR}),
 \qquad
 \frac{\delta B_W}{B_W}
 =D_e-D_{s_W}+\frac12(\delta Z_{WW}+\delta Z_{fL}+\delta Z_{f'L}).
$$

Here $v=2M_W s_W/e$ and the second expression also applies to top
decay. For QCD keep just the quark shifts.

For the Z we vary the left and right couplings separately. Factor out
$e/(s_Wc_W)$ and put $g_L=T_3-Q_f s_W^2$ and $g_R=-Q_f s_W^2$.
The variations including the common factor are

$$
 \delta g_i=g_i\left(D_e-D_{s_W}-D_{c_W}
               +\tfrac12\delta Z_{ZZ}+\delta Z_{fi}\right)
     +Q_f\left(-2s_W^2 D_{s_W}+\tfrac12 s_W c_W\delta Z_{AZ}\right).
$$

For opposite helicities vary
$(1-\lambda\beta)g_L+(1+\lambda\beta)g_R$, where $\lambda=\pm1$
is twice the first daughter's helicity and $\beta^2=1-4m_f^2/M_Z^2$.
For equal helicities vary $g_L+g_R$. For the unpolarized call vary
$(1-r)(g_L^2+g_R^2)+6r g_Lg_R$ with $r=m_f^2/M_Z^2$.
All external momenta remain fixed.

## Numerical checks

Both reduction orders use quadruple-precision CutTools integrands,
disabled loop and helicity filtering and the OneLOop threshold
$10^{-10}$ GeV$^2$ after initialization. The [probe](decay.f)
requires status 120 for every call. Mode 4 supplies the tables and
mode 5 checks them. The controls test the Born angular weights for
neutral decays, the total Born square for charged parents, the spin
sums and rotation invariance of the unpolarized result. Doubling the
scale changes each finite term by $\log(4)$ times its pole.

The real and imaginary single poles are tested against the soft
factor. Use outgoing charges $q_i$, reversing the sign for the parent.
For two colored legs use charges $+1,-1$ and replace $e^2$ by
$C_Fg_s^2$. With $\cosh\chi_{ij}=|p_i\cdot p_j|/(m_i m_j)$,
the predicted coefficient of $1/\epsilon$ in $2B^*V$ is

$$
 -\frac{2e^2 |B|^2}{16\pi^2}
 \left[\sum_i q_i^2+
   2\sum_{i<j}q_iq_j\frac{\chi_{ij}-i\pi\Theta_{ij}}{\tanh\chi_{ij}}
 \right].
$$

Here $\Theta_{ij}=1$ for two outgoing daughters and zero otherwise.
Omit neutral legs before evaluating the rapidity. The double pole
must vanish.

The `native-` files preserve the ordinary scalar-integral inputs.
Rounding a subtraction of large energies can change a small invariant
on the scale of a light mass squared. For the main tables the driver
also links a separate scalar-integral wrapper in a private directory.
In a three-point decay, each momentum difference of two loop
denominators squares to an external mass squared. The wrapper restores
this value if the difference is within $10^{-9}$ GeV$^2$. It verifies
that these windows do not overlap. The two runs share the loop
numerators, couplings and counterterms.

| Parent | Largest control difference, native | With restored shell inputs |
|---|---:|---:|
| $h$ | $1.05\times10^{-7}$ | $1.95\times10^{-15}$ |
| $Z$ | $4.20\times10^{-8}$ | $2.67\times10^{-15}$ |
| $W^\pm$ | $3.35\times10^{-8}$ | $8.38\times10^{-15}$ |
| $t,\bar t$ | $6.69\times10^{-14}$ | $6.50\times10^{-16}$ |

These are absolute control differences divided by the corresponding
spin-averaged Born square. The table compares internal reference
checks. No disagreement with a separate program is folded into the
reference data.

## A charge and spin check on the saved tables

From the checkout root, with only the Python 3 standard library, run

~~~sh
python3 -B tests/checks/charged-decay-madloop/audit-spins.py
~~~

[The script](audit-spins.py) reads the restored-shell helicity tables,
[the external top residues](residues.md) and the independent
[two-component Feynman amplitudes](../charged-decay-reference/).
For each allowed spin with nonzero Born amplitude it compares the
complex single pole and finite coefficient using

$$
\frac{2 B^* V}{2 |B|^2}=\frac{V}{B}.
$$

The spin rotation and common color weight cancel in this ratio.
Using the Born square for that spin makes the check sensitive to a
small helicity amplitude, even when other spins dominate the sum.
For each external top or antitop the electroweak comparison adds
$i\,\operatorname{Im}(\delta Z_L^F-\delta Z_L^U)/2$ to the MadLoop
finite ratio. The script reverses the antitop daughter order to
match the signed reference.

All 1,384 nonzero spin slots cover 276 signed coefficients at two scales.
The largest absolute difference in either ratio was
$9.78\times10^{-15}$ or less. The regression limit is $5\times10^{-13}$.
For the 312 slots excluded by angular momentum or neutrino chirality,
the script checks the Born square and both complex interferences
directly to $10^{-24}$ GeV$^2$. There is no division by a small
numerical residual in a forbidden spin slot.

This is a consistency check of the saved reference calculations.
It does not run MadLoop or HEPCAT. A common amplitude phase cancels
in the ratio. Interference alone cannot determine the loop amplitude
where the tree vanishes.

## Reproduction

Use the [same MG5_aMC 3.8.1 installation and
UFO](../sm-loop-madloop/README.md), Python 3.9 or later, NumPy,
mpmath, GNU Fortran and Make. From the checkout root provide absolute
paths without spaces.

~~~sh
MG5=/path/to/MG5_aMC_v3_8_1
UFO=/path/to/loop_qcd_qed_sm
ref="$PWD/tests/checks/charged-decay-madloop"
mkdir -p tests/results
work=$(mktemp -d "$PWD/tests/results/charged-decays.XXXXXX")
cd "$work"
python3 "$ref/decays.py" "$MG5" "$UFO"
~~~

Use `--parents h` to select the Higgs decays, for example.
`--reuse` rebuilds the probes in existing projects and `--replay`
recomputes the tables and checks from saved raw logs.
