# Charged-current transfer between two different doublets

The [physical list](../weak-fks/weak_channels.py) takes two distinct
weak doublets and all eight allowed choices of incoming charge.
Each outgoing particle is the partner of the beam on its own line.
There are 24 leptonic, 72 semileptonic and 24 four-quark reactions.
The axes and the spin labels follow the physical beam order. A neutrino
has one active spin. The angle is the direction of the first daughter
relative to the first beam in the center-of-mass frame at Born level.

The [signed Feynman check](reference_weak.py) evaluates the $W$
exchange and the two open lines in this orientation. For unequal masses
a boost along the transfer first removes its energy. A second boost
removes the common transverse momentum of the endpoints. The calculation
checks a second transverse basis and a second loop momentum routing.
It also checks cancellation of the UV poles, the massive soft poles and
the scale variation of the finite answer.

The [MadLoop check](madloop.py) requests the physical process directly.
It permutes whole generations in the parameter card. The virtual
interferences include the independent real on-shell shifts from
[terms.py](terms.py). The scalar pieces proportional to each endpoint
mass receive their own variations. The mixed quark amplitude also has
an octet component. The signed test retains it even though the octet
is orthogonal to the single Born color singlet.

## Repeat the pointwise comparisons

Use the [independent reference setup](../inverse.md#independent-phase-space-points)
for the binary128 COLLIER libraries, MadGraph and the massive UFO.
Run from the HEPCAT root, with a fresh scratch directory.

~~~sh
d="$PWD/tests/SM-1-loop-inventory/scattering/weak-transfer"
out="$PWD/tests/results/weak-transfers"
mkdir -p "$out/ml"
for i in {0..23}
do
    mkdir -p "$out/signed/$i"
    python3 -B "$d/reference_weak.py" "$LIBS" "$out/signed/$i/reference.csv" --slot "$i"
done
(cd "$out/ml" && python3 -B "$d/madloop.py" "$MG5" "$UFO")
python3 -B "$d/merge.py" "$out/ml" "$out/signed" "$out/points"
~~~

The project indices 0 through 7, 8 through 15 and 16 through 23 are
the leptonic, semileptonic and four-quark groups respectively. A single
index can be selected with `--slot N` for the signed test, `--index N`
for MadLoop and `--slots N` at the merge. The merge also accepts
separate projects in `ml/work-N/`. Each reaction needs both physical
points at $M_Z$ and $2M_Z$. The lepton table sums the EW and QCD
insertions at fixed spin and sums colors for the interference. In the
semileptonic cases the singlet has norm squared three. The quark table
retains all interference orders separately, with singlet and octet
norms squared nine and two. For physical averages divide the fixed
spin and color sum by the initial color multiplicity and the number of
physical initial spins.

## Independent integration checks

The [public host command](../../../../Documentation/Source/SM-loop-hosts.md#charged-current-transfer)
runs HEPCAT under both Monte Carlo hosts. With `--native-ufo` the
[virtual sampler](virtual.py) requests a new grid at the survey energy
and cuts. It checks all physical helicities first. The emitted gluon
can couple to the color singlet on legs 2 and 4, or to the singlets on
1 and 3 and on 2 and 4. The independent real trees come from MadGraph.
This comparison shares the definition of the unresolved observable.
The [native MadFKS calculation](../weak-fks/) supplies the separate
check of subtraction and integration.

For lightweight checks of the table, inputs, spin enumeration and
angular Jacobian run

~~~sh
python3 -B tests/SM-1-loop-inventory/scattering/weak-transfer/test_transfer.py
python3 -B tests/checks/test_sm_transfer_sampling.py
~~~
