# Two incoming gluons and two colorless bosons

Use the elementary SM model. Select AA, AZ, Ah, Zh, ZZ, W+W- or hh
with the first listed daughter at angle θ from the first gluon.
All incident and final particles are on shell. The loop includes
all six quark masses and both orders of the charged current.
Use the same electroweak parameters as the rest of model 1, with
zero widths, and the model value of the strong coupling.

~~~
build=tests/results/build
dir=tests/results/fusion
"$build/hepcat-loop-formulas" models sm gluonfusion.Zh.xyLh.loop mathematica
"$build/hepcat-sm-loop" models gluon-fusion --spinas "$dir"
cmake -S "$dir" -B "$dir/build" -DHEPCAT_BUILD="$PWD/$build" -DSPINAS_ROOT="$PWD/../spinas"
cmake --build "$dir/build"
"$dir/build/pair-run" models W+W- 500 -0.4
ctest --test-dir "$build" -R sm_gluon_fusion --output-on-failure
~~~

Build HEPCAT with HEPCAT_SM_PAIR and its tensor integral library for
numerical evaluation. Symbolic construction works independently.
Use latex for LaTeX. Replace the last component of the formula key
by box, higgs or axial to inspect the four-link product and the
two possible shorter contributions. The loop entry is the sum.

## Spinors and integration

Use the same two transverse directions x and y on both incoming
gluons. The outgoing directions in the scattering plane share the
transverse axis $t=(\cos\theta,0,-\sin\theta)$. The other directions
are y, L for a longitudinal massive spin, and h for the scalar.
Use q on a massless leg to test the Ward identity, replacing its
spin by the incoming momentum divided by the absolute energy.
Each coefficient multiplies one adjoint color delta.

The cyclic spin product uses two-component columns. A link between
like ends gives the mass. The opposite ends give the shifted
momentum dyad. Contract the entries of the loop dyad in pairs with
$2(\partial_{00}\partial_{11}-\partial_{01}\partial_{10})$ or
attach them to the three chords. The resulting LoopPairD functions
have four external mass squares, two diagonal invariants and four
internal mass squares in cyclic order after their tensor labels.
The open variables LoopS and LoopCosTheta specify the point.

At rank four a factor of $4-D$ multiplying an ultraviolet pole
can leave a finite local term. A local parity-odd term is proportional
to the antisymmetric product of the four polarization dyads. It
vanishes upon exchanging the two gluons in the symmetric color
trace. Average this part over the two chiral readings of the cyclic
product. Retain the full nonlocal parity-odd coefficient, including
the difference between the up and down masses. The longitudinal
W tests are sensitive to this distinction.

For the two-gluon triangle define
$I=-m_q^2 C_0(0,0,s;m_q^2,m_q^2,m_q^2)$ with the common loop factor
removed. The scalar end supplies $(1-4m_q^2/s)I+2m_q^2/s$.
For Zh only the divergence of the axial current contributes to
the shorter product. Its mass-independent part cancels over
complete doublets. The remaining mass dependence is proportional to
$I$. There is no neutral vector pole in this term.

## Checks

Use the [linear and circular projections](../../tests/checks/gluon-boson-reference)
and the [MadLoop data](../../tests/checks/gluon-boson-madloop) for three
points from 300 to 800 GeV. Unlike a Born interference the signed
complex comparisons test both parts directly. The UFO amplitudes
multiply the trace of two color generators. The single external Z in
Zh requires the vertex phase conversion documented with the reference.
The native and exact external invariant replays are recorded separately.
For Ah the reversed closed line cancels the entire amplitude.

The SPINAS project evaluates the symbolic expression at the requested
point, sharing integrals across spin states. Call amp with doubled
helicities and two color labels from zero to seven. The amp2 result
averages over the incident spins and colors. Neither the symmetry
factor of identical final particles nor the phase space is included.
This checks gluon fusion only. Other crossings have different physical
continuations.

For scalar exchange combine the factor of $s$ from the external spin
products with the quark coefficient before exporting. With $r=m_q^2$
the product is $2g^2 y m_q[2-(s-4r)C_0]$ in the conventions above.
Only the exchanged Higgs denominator remains in that factor.
