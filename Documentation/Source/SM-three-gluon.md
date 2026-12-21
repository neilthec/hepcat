# Three gluons at exactly null momenta

Use the two complex on-shell branches and strip the common color
structure $f^{abc}$ in the incoming order. The SPINAS client can
restore it with zero-based adjoint colors. The form factor here
uses the same conserved color current as the transverse two-point
calculation. Its external residues are specified below. Setting all
invariants to zero before integration is important. Taking a
collinear limit of a higher-point loop amplitude can instead involve
a [singular splitting vertex](https://arxiv.org/abs/hep-th/0501240).

## Sewing the spin products

For example, take the square branch. The two mixed-helicity seeds
and the fundamental couplings must pass the model checks. For
$++-$ the Born product is $\sqrt{2}g_s[12]^3/([23][31])$.
For $+++$ choose a common angle reference. Every metric pairing
between two identical-helicity spin dyads then vanishes. Give the
three links momenta $L+p_1,L-p_3,L$ and shift the loop so the
constant part of $L$ is $y p_3-x p_1$. Write $z=1-x-y$. For one
chirality the three remaining brackets are proportional to
$-y,-z,-x$, respectively. The other chirality gives the same
product. The reference spinors cancel. The two color orientations
give the commutator with weight $T_R=1/2$.

The momentum-independent denominator has mass squared $m_q^2$.
The three polarization normalizations and two chiralities give
$4\sqrt{2}$. Integrating $xyz$ over the simplex gives $1/120$.
With $a_s=g_s^2/(16\pi^2)$ we obtain

$$
 \mathcal M^{(1)}_{+++}
 =g_s a_s\sum_q\frac{T_R}{15\sqrt{2}\,m_q^2}[12][23][31].
$$

Parity gives the angle branch. This coefficient can also be checked
against [Henning, Lu and Murayama, Eq. 2.57](https://arxiv.org/pdf/1412.1837#page=30).
The expression assumes a nonzero mass for each quark. Sending one
mass to zero after setting the invariants to zero is singular.

## The coefficient of the tree

In the conserved-current convention the same two transverse spin sums
as in sew_gluon_two fix this term. With $C_A=3$ and $n_f$ active
massive flavors write $b=11 C_A/3$, $h=4T_R n_f/3$ and
$H=\sum_q (4T_R/3)\log(\mu^2/m_q^2)$. The massless products are
scaleless. Retaining their UV and IR labels gives the proper coefficient

$$
 P=a_s[-b(\Delta_\mathrm{UV}-\Delta_\mathrm{IR})+h\Delta_\mathrm{UV}+H].
$$

Use dimensional regularization for both labels. The symbolic output
writes LoopUVPole for the UV pole and 1/LoopEpsilon for the IR pole.
Each external color residue varies by $-P$. The active-flavor
$\overline{\mathrm{MS}}$ coupling shift is
$-a_s(b-h)\Delta_\mathrm{UV}/2$. The one-loop coefficient multiplying
the mixed-helicity tree is then $-a_s(b\Delta_\mathrm{IR}+H)/2$.
This separation of a vanishing integral into two pole labels is
conventional. It agrees with the
[conserved color projection](https://arxiv.org/abs/hep-ph/9406271).
Do not substitute an ordinary external gluon field shift into just
one of these terms.

## Running the example

~~~cpp
using namespace hepcat::sm_loop;
const auto f=sew_gluon_triplet(sm);
const auto x=gluon_triplet_spinors(f,{1,1,1});
std::cout << x.loop.latex() << '\n';
const auto r=evaluate_gluon_triplet(f,sm);
const auto a=gluon_triplet_project(r,{1,1,-1},false,{1.L,1.L,1.L});
~~~

The third argument selects the angle branch when true. The last
argument supplies the three nonzero cyclic brackets in order.
The other branch vanishes. Real collinear kinematics do not
supply these data. From the repository root

~~~sh
"$build/hepcat-loop-formulas" models sm ggg.ppp.loop latex
out=tests/results/three-gluon
"$build/hepcat-sm-loop" models three-gluon --spinas "$out"
cmake -S "$out" -B "$out/build" -DHEPCAT_BUILD="$build" -DSPINAS_ROOT="$SPINAS_ROOT"
cmake --build "$out/build" --parallel 2
"$out/build/three_gluon-run" models
ctest --test-dir "$build" -R '^sm_gluon_triplet' --output-on-failure
~~~

The [signed reference](../../tests/checks/three-gluon-reference/) checks
the two-component traces independently, all spins, both branches and
two scales. The compiled SPINAS test checks color permutations and
the full color norm. There is no direct real MadLoop comparison.
