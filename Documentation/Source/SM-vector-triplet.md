# Three massive vector poles

Take the neutral particle at rest and the outgoing negative and positive charged
particles along the positive and negative third axis. Write
$E=M_Z/2$, $k=i\sqrt{M_W^2-E^2}$. The momentum dyads of the W pair are
$\mathrm{diag}(E+k,E-k)$ and $\mathrm{diag}(E-k,E+k)$.
To obtain their longitudinal spin dyads interchange $E$ and $k$ and divide
by $M_W$. The other spin dyads point along $x,y$, with $z$ also available
at rest. Take bilinear contractions on this sheet, including the factors of $i$.
For example, xLy means an x-polarized Z, a longitudinal W- and a y-polarized W+.

## Construction

Use every proper product from the loop planner. At each cubic vector
insertion keep a separate coefficient for the part of the spin sum along
its momentum $P$. Suppose the next link carries $Q=P+K$ and the
external spin is $X$. Write $(A,B)$ for the symmetric contraction of
the two dyads. The part of the cubic product acting on $P$ is
$$
 V(P)=g\big[(X,P+Q)P+(X,P)(K-P)-(Q+K,P)X\big].
$$
The next longitudinal contraction then gives
$$
 (Q,V(P))=g\big[K^2(X,Q)-(X,K)(Q,K)\big].
$$
This cancellation holds before integration, with no shell restriction on
$P$ or $Q$. It removes the apparent rank-nine terms in this example.
The resulting bubble and triangle coefficients have rank at most seven.

For three vector insertions around a closed fermion loop any two loop
momenta enclose one insertion on the shorter arc. Perform this spin
contraction before choosing a starting point for the trace. Continue
its metric coefficient from $-2$ to $2-D$, with $D=4-2\epsilon$. This
amounts to multiplying the single metric term by $1-\epsilon$ and
retaining its finite contribution from the UV pole. Do not also count
the orthogonal momentum pair. Sum the full fermion generations with
their color factors. An isolated anomalous chiral trace has no such
scheme-independent interpretation.

The tree coefficient multiplies the shifts of the weak coupling and
cosine, two W residues and one Z residue. Include also the photon
admixture on the neutral leg. The soft pole from the charged pair
survives even though the three masses cannot describe a real decay.
The finite coefficient is a continued pole vertex in GeV.

## Examples

~~~cpp
using namespace hepcat::sm_loop;
const auto f = sew_vector_triplet(sm,"xLy");
const auto x = evaluate_vector_triplet(f,sm,model_ew_inputs(sm));
std::cout << f.loop.latex() << '\n' << x.total.finite << '\n';
~~~

Build with HEPCAT_SM_PAIR enabled and a COLLIER library. From the project root

~~~sh
"$build/hepcat-loop-formulas" models sm ZWW.zLL.loop latex
"$build/hepcat-loop-formulas" models sm ZWW.xLy.proper mathematica
out=tests/results/zww
"$build/hepcat-sm-loop" models vector-triplet --spinas "$out"
cmake -S "$out" -B "$out/build" -DHEPCAT_BUILD="$build" -DSPINAS_ROOT="$SPINAS_ROOT"
cmake --build "$out/build" --parallel 2
"$out/build/pair-run" models
ctest --test-dir "$build" -R '^sm_vector_triplet' --output-on-failure
~~~

The linked SPINAS client precomputes 27 coefficients and applies them
to linear combinations of spin dyads in the stated frame. The formulas
directory contains the tree, proper term, shift and loop correction for
each spin in LaTeX and Mathematica. At the model inputs and $\mu=M_Z$,
xLy has zero tree and finite coefficient $-0.03822495+0.10909388i$ GeV.
Use the signed amplitude since its tree interference vanishes.

The [independent Feynman reference](../../tests/checks/closed-zww-reference/)
covers all spins, the boson and fermion sectors and their sum at two scales.
Both calculations use COLLIER for the integral coefficients. There is no
real on-shell MadLoop decay here. The [MadLoop pair test](../../tests/checks/ew-ww-outgoing-madloop/)
checks selected numerators with the neutral momentum away from its pole.
