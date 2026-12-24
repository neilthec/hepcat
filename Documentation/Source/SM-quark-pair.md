# Four-quark amplitudes at one loop

The elementary interactions of model 1 determine 27 flavor assignments
when the CKM matrix is the identity. Here $i,j$ denote generations and
$u_i,d_i$ denote the members of their quark doublets.

| Initial and final state | Count | Pairings |
| --- | ---: | --- |
| $q_i\bar q_i\to q_j\bar q_j$, $i<j$ | 12 | Neutral annihilation |
| $q_i\bar q_i\to q_i\bar q_i$ | 6 | Neutral annihilation and exchange |
| $u_i\bar u_i\to d_i\bar d_i$ | 3 | Neutral annihilation and charged exchange |
| $u_i\bar d_i\to u_j\bar d_j$, $i\ne j$ | 6 | Charged annihilation |

The two spinor columns lie on legs 1 and 4. Their rows are 2 and 3
for annihilation and 3 and 2 for exchange. The first pair is incoming.
All helicities are twice the physical helicities in this order. Define
$z$ to be the cosine of the angle between 1 and 3 in the center-of-mass
frame. The integral prescriptions use $s+i0$ and real pole shifts as in
the [massive charged currents](SM-semileptonic-current.md). All charged
fermion masses are kept. Widths vanish. The top is treated as an
external on-shell quark with real field shifts. Absorptive parts of the
loop products are retained. This is a partonic virtual
amplitude. Real radiation and an infrared prescription are required
to obtain a cross section.

## Sewing and color

With $\mathrm{tr}(T^aT^b)=\delta^{ab}/2$, write the spin amplitude as
$C_1 M_1+C_8 M_8$, where
$$
 C_1=\delta_{21}\delta_{34},\qquad C_8=T^a_{21}T^a_{34}.
$$
The model supplies both transverse gluon seeds and the common quark
coupling. After the spin sums, the only differences between the
color-singlet photon projection and a single gluon on the same open
line are the couplings and the order of the color matrices. For instance,
a gluon around a singlet end gives $C_F=4/3$, whereas
$\sum_b T^b T^a T^b=(C_F-C_A/2)T^a$ at a gluon end, with $C_A=3$.
When the two adjoint links run between the lines, the two orders give
$$
 (T^b T^a)_{21}(T^b T^a)_{34}
   =\tfrac29 C_1-\tfrac13 C_8,\qquad
 (T^b T^a)_{21}(T^a T^b)_{34}
   =\tfrac29 C_1+\tfrac76 C_8 .
$$
For a photon and a gluon both orders are needed. Coupling a gluon to a
line with a weak transition inserts it on the intermediate quark, whose
mass can differ from that of the external quark. A weak transition
between the two lines also permits a mixed $W$ and gluon product.

For identical flavors, interchange the two rows before reducing the
spin products, as in [elastic lepton scattering](SM-elastic-pair.md).
For partners, the same interchange produces the charged current. The
squared momentum for that current is $t=(p_1-p_3)^2$.
In each case express the crossed color products in the original basis
and apply the relative minus sign of the fermion pairing exactly once.
$$
 \begin{pmatrix}M_1\\M_8\end{pmatrix} =
 \begin{pmatrix}M_1^{(s)}\\M_8^{(s)}\end{pmatrix} -
 \begin{pmatrix}1/3&4/9\\2&-1/3\end{pmatrix}
 \begin{pmatrix}M_1^{(t)}\\M_8^{(t)}\end{pmatrix}.
$$
Here the superscript $(t)$ denotes an unsigned exchanged product. The
charged transfer in the code already includes its minus sign. Apply
this relation separately at each coupling order before squaring.

## Two gluons meeting an open line

The physical three-gluon product contributes to the octet. Its spin
projection extends the [static calculation](SM-static-gluon.md) to
nonzero transfer $k^2$. Let $p,p+k$ be the two momenta along the quark
line, both of mass $m$. Denote by $S$ the sum of the two like-spinor
contractions and by $V(X)$ the sum of the two unlike contractions with
the spectator spinor matrix $X$ inserted. For a transverse spectator
$k\cdot X=0$. Let $r,r+k$ be the gluon momenta and $p-r$ the internal
quark momentum. With $r=x p-y k+\ell$, the spin contractions give
$$
  2(r\cdot X)[D m S+(2-D)V(p-r)]
$$
from the part symmetric in the two polarization ends. This follows
from replacing the like internal spinors by $m$ and the unlike ones by
$p-r$ before integration. The antisymmetric part follows from
$A\widetilde B+B\widetilde A=2(A\cdot B)\,1$, with tilde denoting
the adjugate. After the odd powers of $\ell$ integrate to zero it gives
$$
 -8m x(p\cdot X) S + [2k^2(1-x)+8m^2x]V(X).
$$
In the first expression $V(p-r)$ contributes $(1-x)m S$ plus a
term linear in $\ell$. Contracting that linear term with $\ell\cdot X$
retains the metric moment $C_{00}$. The coefficient of $V(X)$ becomes
$$
 2k^2(C_0+C_1)-8m^2C_1+2(D-2)C_{00},
$$
and the coefficient of $(p\cdot X)S$ becomes
$2m[2C_1+(D-2)C_{11}]$. These moments have chords $0,-p,k$ and masses
$0,m,0$. The first coefficient moment $C_1$ integrates $-x$. The
dimension $D=4-2\epsilon$ multiplies the unexpanded moment, retaining
its finite rational term. The two-component external spinors stay in
four dimensions. In the conventional vector and magnetic form factors
these projections agree with
[Manohar, Eqs. (31) and (32)](https://arxiv.org/pdf/hep-ph/9701294#page=10).

Add the remaining $C_A/2$ fraction of the external field variation
once per line. The inverse transverse color product enters as
$-\Pi(k^2)$ with its ultraviolet pole subtracted. Here $g_s$ is an
$\overline{\mathrm{MS}}$ coupling with all six triplets active.
Masses in the closed quark product are independent of this subtraction.
No finite heavy-flavor decoupling or evolution of the supplied coupling
is applied.

## Symbolic and numerical use

~~~cpp
#include "model.hpp"
#include "sm_quark_pair.hpp"

using namespace hepcat::sm_loop;
hepcat::model sm("models",1,"SM",4);
auto formula=sew_quark_pair(sm,"u","c",{-1,1,-1,1});
auto wl=formula.qcd.octet.mathematica_compact();
auto tex=formula.mixed.singlet.latex_compact();
quark_pair p(sm,"u","t",model_ew_inputs(sm),quark_channel::charged);
auto event=p.evaluate(500.L*500,.4L);
auto spin=event.helicity({-1,1,-1,1});
auto correction=event.average.correction();
~~~

The first example gives $u\bar u\to c\bar c$. For annihilation into
the other member of a weak doublet, either member can be incident.
For example, `sew_quark_pair(sm,"d","u",{-1,1,-1,1})` gives
$d\bar d\to u\bar u$. The charged transfer and its vertex corrections
use the orientations of the two charged interactions in the model.
The second example gives
$u\bar d\to t\bar b$. To get $d\bar u\to b\bar t$, give the
down-type labels `"d","b"` for that charged current. Both labels must
belong to the same charge sector and to distinct generations.
The model determines the two partners. The entries `electroweak` and
`strong` are the two tree contributions, and `ew`, `mixed` and `qcd`
carry the three one-loop orders. Couplings are included in every entry.

~~~sh
hepcat-loop-formulas models sm quarkpair.u.c.-+-+.qcd.8 mathematica
hepcat-loop-formulas models sm quarkcurrent.u.t.-+-+.mixed.1 latex
hepcat-sm-loop models quark-pair u c --spinas tests/results/qq
hepcat-sm-loop models quark-current u t --spinas tests/results/udtb
~~~

In the formula command the two tree names are `bornEW` and `bornGG`.
Each export writes the two color coefficients for all five terms and
all sixteen spin choices as LaTeX and Mathematica. The symbolic
commands work without COLLIER. The numerical library and the SPINAS
client require a build with `HEPCAT_SM_PAIR=ON`. Use the binary128
COLLIER build for the light-quark checks.

~~~sh
cmake -S tests/results/qq -B tests/results/qq/build \
    -DHEPCAT_BUILD="$PWD/tests/results/build" -DSPINAS_ROOT="$PWD/../spinas"
cmake --build tests/results/qq/build --target pair-run
tests/results/qq/build/pair-run models 500 0.4
~~~

The process returns signed color coefficients at fixed spins.
`summed(h)` sums the initial and final colors for a given spin,
with no averages. `average` sums over spins and colors and divides by
36. The tree array is ordered $e^4,e^2g_s^2,g_s^4$. The virtual array
is $e^6,e^4g_s^2,e^2g_s^4,g_s^6$. It contains the complex $2B^*V$.
Use the real part for the interference in a rate. The color sum uses
$9B_1^*V_1+2B_8^*V_8$. For a charged annihilation with different
doublets the octet loop has no tree with which to interfere. The
[signed reference](../../tests/checks/quark-pair-reference) tests it
directly. [MadLoop](../../tests/checks/quark-pair-madloop) tests the
interferences wherever they contribute.

The checks use $(\sqrt{s},z)=(500,0.4)$ and $(800,-0.27)$ in GeV,
with $\mu=M_Z,2M_Z$. They check every spin, both color coefficients,
ultraviolet cancellation, the infrared color matrix and the change
with scale. With the coupling held fixed, the coefficient of
$\ln(\mu_2^2/\mu_1^2)$ equals the infrared residue plus
$7\alpha_s/(4\pi)$ times the strong Born term for the pure strong
loop. Only the infrared residue contributes at the other two orders.
These checks concern virtual amplitudes at the stated points.

The stand-alone test accepts `direct`, `elastic`, `partners`, `charged`
or `all`. When SPINAS is present the generated client covers all four
sets and the native smoke test replays one neutral process.

~~~sh
ctest --test-dir tests/results/build -R '^sm_quark_' --output-on-failure
tests/results/build/test_sm_quark_pair models tests/checks partners
~~~

## Elastic beams from different doublets

For $u\bar s\to u\bar s$ use the incoming labels `u S U s`.
As in the annihilation example, set `b` to the build directory.

~~~sh
out=tests/results/u-S-elastic
"$b/hepcat-loop" models u S U s --require-crossing --list --spinas "$out"
python3 "$out/run_hosts.py" --models models --build "$b" --spinas "$SP" \
  --calchep "$CH" --madgraph "$MG" --roots 500 --cut .8 --radiation-fraction .04
~~~

The helicity order is that of the two incident quarks or antiquarks
followed by their corresponding outgoing particles. A C++ example is

~~~cpp
auto a=sew_quark_pair(sm,"u","S",{-1,1,-1,1},quark_channel::transfer);
auto mixed_singlet=a.mixed.singlet.latex_compact();
auto mixed_octet=a.mixed.octet.mathematica();
~~~

The color tensors connect legs 1 and 3 and legs 2 and 4.
The two squared norms are still 9 and 2. For the integrated
subtraction the soft correlations must also follow the crossed
lines. In particular, the singlet is now diagonal under the pair
operator on legs 1 and 3. For a quark and an antiquark the
charge flow on the second line is reversed relative to the case
of two quarks. Both the symbolic and numerical calculations use
the same orientation. For weak partners
HEPCAT exchanges the rows, inserts the charged current and brings
both color components back to the original basis. For equal charges
of the same flavor it exchanges the outgoing spinors and subtracts
this second neutral pairing. The new basis coefficients are
$(S/3+4O/9,2S-O/3)$ for an exchanged singlet and octet $(S,O)$.
The signed sum precedes the interference at each order. The
two-particle symmetry factor belongs in the integration.

Use `u d U D` for an up and a down quark, or `u u U U` for
two up quarks. The first two labels again specify the beams with
`--require-crossing`. For a quark and its antiparticle of the same
flavor select the annihilation calculation, which includes the
neutral exchange.
