# Neutral boson scattering with no Born term

Use the letters A, Z and h in sorted order for the two incoming and two
outgoing particles. Model 1 gives twelve such channels with no tree
amplitude. The code includes every model fermion that can circulate
and both orientations of the charged vector. All internal and external
masses and the on-shell coupling come from the same model. Widths vanish.

~~~sh
build=tests/results/build
"$build/hepcat-loop-formulas" models sm neutralboson.AAZh.xyLh.loop mathematica
"$build/hepcat-loop-formulas" models sm neutralboson.AAAA.xxtt.expanded latex
"$build/hepcat-sm-loop" models neutral-boson --spinas tests/results/light
cmake -S tests/results/light -B tests/results/light/build \
  -DHEPCAT_BUILD="$PWD/$build" -DSPINAS_ROOT="$PWD/../spinas"
cmake --build tests/results/light/build
tests/results/light/build/pair-run models AAZZ 300 0.3
ctest --test-dir "$build" -R sm_neutral_boson --output-on-failure
~~~

The formula command uses the [linear axes](SM-gluon-fusion.md). L is
also available for either incoming Z. Use q to replace any external
photon polarization by its momentum divided by the energy. The
generated project uses twice the physical helicity. Its squared
amplitude is summed over the outgoing states and averaged over the
physical incoming spins. Phase space and a possible final-state
symmetry factor belong in the integral. Use a build with HEPCAT_SM_PAIR
and the binary128 integral library for the precision tests. Allow
about 1.2 GB of temporary storage for all 210 pairs of formula files.

## Spin contractions

The cycle term closes four external ends, allowing two to meet at
a local interaction. The joined term sums over pairs that couple
to h or Z. The remaining ends enter a three-point spin product
with a variable third mass square. We fix that invariant to the
square of the sum of the paired momenta. For a Zh pair the two
spin sums act on its open polarization matrix X to give
$X-P(P\cdot X)/M_Z^2$. The term parallel to P contributes even
when the on-shell polarization was transverse to the external Z.
The sum of cycle and joined is loop. Both AAAh and Ahhh vanish by
charge reversal. Zhhh can have a nonzero axial part.

Use expanded to obtain explicit coefficients of B, C and D moments.
The equivalent compact form retains the entire polynomial inside
LoopSpinIntegral. Its arguments are the number of links, the chiral
prescription, the numerator, the optional reflected numerator for
prescription 2, the four entries of each successive momentum shift,
the cyclic invariants (then both diagonals for four links), and the
squared link masses. The shift on the closing link is zero and omitted.
For two links there is only one invariant.

LoopEntry0 through LoopEntry3 denote the row-major entries of the
loop dyad. LoopEntry4 is the orthogonal length t with $t^2=-\ell_\perp^2$.
LoopEntry5 is $\epsilon=(4-D)/2$. Expand in these entries and pair
each loop entry with a shift or its complement in the determinant.
The latter gives 2 for the diagonal pair and −2 for the off-diagonal
pair and consumes one metric coefficient. Odd powers of t vanish.
Each $t^{2q}$ consumes q metric pairs with factor
$(-1)^q\prod_{j=0}^{q-1}(2j-2\epsilon)$. Only terms through first
order in $\epsilon$ are needed here since all these cycles have at
most simple poles. In prescription 1 the metric in the chiral triangle
carries $(D-2)/2$ and an independent orthogonal insertion would count
it twice. Prescription 2 averages the orthogonal terms of the two
chiral readings in the four-vector trace, as in gluon fusion.
Prescription 0 is the ordinary polynomial integral. This projection
takes place separately for each spin product and reuses the table
of moments at fixed kinematics.

## Checks

Compare the full complex coefficients to the independent
[Feynman calculation](../../tests/checks/neutral-boson-reference/)
and [MadLoop](../../tests/checks/neutral-boson-madloop/).
Only the sum of the two terms should be compared across different
continuations. The test checks the linear projections, the complex
helicities, each squared helicity and the average for each channel.
It also tests ultraviolet cancellation, the photon Ward identities
and two direct comparisons with the expanded tensor form. The
MadLoop notes give the phase convention and the effect of keeping
the logarithm of the mass ratio at the precision of its input.
