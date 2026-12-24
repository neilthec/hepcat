# Neutral bosons to neutrino pairs at one loop

The C++ function `sew_neutrino_boson(model,pair,field,x,y)` returns exact
`amp_expression` objects for the tree and the complete one-loop coefficient
in a linear polarization basis. The ordered masses are those of the two
incident bosons followed by two zeros. The elementary SM model supplies
the masses, the chiral couplings and the scalar and vector spin sums.
The charged partner of each neutrino retains its own mass.

| Incident pair | Outgoing flavor | Leading order |
| --- | --- | --- |
| AA, AZ, Ah, hh | ne, nm, nl | Square of the one-loop amplitude |
| ZZ, Zh | ne, nm, nl | Tree, with a virtual correction at the next order |

## Spin products and assembly

Take the first incident particle along \(+z\) and let the outgoing
neutrino make an angle \(\theta\) with that axis, with positive \(x\).
Use \(s=\) `LoopS` and \(\cos\theta=\) `LoopCosTheta`.
For an open product \(X\) define

\[
 V(X)=\sqrt{s}\,(-\sin(\theta/2),\cos(\theta/2))\,
           X\binom{\cos(\theta/2)}{\sin(\theta/2)} .
\]

The right column belongs to the outgoing antineutrino. The physical
helicities are \((-1,+1)\) in doubled units. With \(k_1,k_2\) incident
and \(p_3,p_4\) outgoing, set \(r=p_3-k_1\), \(r'=p_3-k_2\).
For \(Z\) polarization dyads \(X,Y\), left coupling \(g\) and the
\(ZZh\) coupling \(H\), the nonzero tree products are

\[
 B_{ZZ}=-g^2\left[
 \frac{V(X\,\operatorname{adj} r\,Y)}{r^2}
 +\frac{V(Y\,\operatorname{adj} r'\,X)}{r'^2}\right],
 \qquad
 B_{Zh}=-\frac{g H V(X)}{s-M_Z^2}.
\]

For each proper open cycle the two-component transfer alternates dyads
and their adjugates. An equal-kind spin sum supplies an internal mass.
For a contracted pair use \(X\,\operatorname{adj}Y+Y\,\operatorname{adj}X
=2(X\cdot Y)\mathbf 1\). A closed metric pair carries \(D=4-2\epsilon\)
until the pole and finite terms have been combined. After reduction
at most one free loop momentum remains in each open chain. Its products
with the momentum shifts or other linear factors supply the arguments of
`LoopPairMoment`. No off-shell spinor is needed.

For each ordering, insert a proper three-point product at either end
of the exchanged neutrino when the other end exists at tree level.
An on-shell \(h\nu\bar\nu\) amplitude vanishes, but this does not permit
dropping the scalar insertion on the off-shell line. Include the weak
two-point product on that line for \(ZZ\). A neutral three-boson product
can also end on the conserved outgoing current, with dual dyad \(J\)
defined by \(J\cdot X=V(X)\). Two identical real photons or two
identical scalars have no projection on this spin-one end.
For \(Zh\), insert the current correction, the subtracted transverse
\(Z\) two-point function and the changes of the pole masses, couplings
and external residues. Retain photon and \(Z\) field mixing. All
corrections use the same real on-shell convention as the two-point code.

## Run

From the checkout root, use a build with `HEPCAT_SM_PAIR=ON`,
binary128 COLLIER and a matching SPINAS source directory. Symbolic
output alone also works without the numerical tensor library.

~~~sh
b=tests/results/build
d=tests/results/neutrino-boson
"$b/hepcat-loop-formulas" models sm neutrinoboson.AZ.ne.xL.loop mathematica
"$b/hepcat-loop-formulas" models sm neutrinoboson.Zh.nm.Lh.tree latex
"$b/hepcat-sm-loop" models neutrino-boson Zh ne --spinas "$d"
cmake -S "$d" -B "$d/build" -DHEPCAT_BUILD="$PWD/$b" -DSPINAS_ROOT="$PWD/../spinas"
cmake --build "$d/build"
"$d/build/pair-run" models 500 -0.4
ctest --test-dir "$b" -R sm_neutrino_boson --output-on-failure
~~~

Choose x or y for a photon, x, y or L for a \(Z\), and h for a Higgs.
The export includes LaTeX and Mathematica for every linear state.
The linked SPINAS class accepts physical momenta, returns amplitudes in
the specified center-of-mass spin frame and rotates to circular
polarizations. For doubled helicity \(2h=\pm2\) the incident combinations
are \((-h x-i y)/\sqrt2\) and \((-h x+i y)/\sqrt2\), respectively.
The leading square averages over just the physical initial states.
The interference routine returns the complex average of \(2B^*V\).

The full check uses the 18 model-1 families at three kinematic points
and \(\mu=M_Z\). It compares signed linear and circular coefficients
against the independent Feynman reference, then compares physical spin
slots and averages against MadLoop. For the loop-induced rows the
MadLoop observable is \(|V|^2\). For tree rows it is the Born square
and complex interference. A second scale is checked separately on one
event per incident pair. These finite samples do not establish an
identity at arbitrary kinematics.

## Scattering on a neutrino beam

For a neutrino in both the initial and final state give the incident
boson first and the outgoing boson second. The following example
calculates the virtual correction for a photon and an electron
antineutrino producing a Z and an electron antineutrino. The
corresponding tree amplitude vanishes.

~~~sh
"$b/hepcat-loop-formulas" models sm neutrinotransfer.AZ.Ne.xL.loop mathematica
"$b/hepcat-loop" models A Z ne Ne --spinas "$d-transfer"
python3 "$d-transfer/run_hosts.py" --physical-order A Ne Z Ne \
    --build "$b" --models models --spinas "$SP" --calchep "$CH" \
    --madgraph "$MG" --native-ufo "$UFO" --roots 500 --cut 0.8
~~~

Set the installation paths as in the [host guide](SM-loop-hosts.md).
For `ZZ`, `Zh` and `hZ` the first correction is the interference
with the tree amplitude. Omit `--native-ufo` and use the separate
[MadLoop calculation](../../tests/SM-1-loop-inventory/finite-crossed/README.md)
for that comparison. Replace `Ne` with `ne` for a neutrino. The
same convention applies to the other flavors. The last two symbols
before `.loop` in the formula selector describe the linear boson
polarizations. The outgoing transverse x axis lies in the scattering
plane and is orthogonal to the outgoing momentum.

With the incident boson along the positive z axis, let $z$ be the
cosine of the angle of the outgoing boson. The magnitudes of the
incident and outgoing three-momenta are $k=(s-m_1^2)/(2\sqrt{s})$
and $q=(s-m_3^2)/(2\sqrt{s})$. The invariant carried by the neutral
current is $-2kq(1-z)$. For a neutrino its open spin product is
$2\sqrt{kq}(\cos(\theta/2),\sin(\theta/2)) X (1,0)^T$. For an
antineutrino exchange the two end spinors. Both the momentum
insertions and the loop integrals use the crossed momenta. Only
the incident boson contributes a spin average. In C++ use the last
argument `neutrino_channel::scattering` or
`neutrino_channel::anti_scattering` of `sew_neutrino_boson` and
`neutrino_boson`. The `linear` coefficients refer to the incoming and
outgoing bosons. The pair-production helicity accessor rejects this
frame.
