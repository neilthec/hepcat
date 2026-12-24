# Native MadFKS integration for neutrino scattering

The reference calculation uses MG5_aMC 3.8.1 for a neutrino or
antineutrino scattering from a massive charged fermion. There are
96 neutral-current channels once the lepton in the same doublet is
excluded. For each quark or antiquark run the electroweak and QCD
corrections separately. The electroweak run includes the Born term.
The QCD run omits it. The 168 integrations use independent seeds.

The labelling and phase-space conventions agree with the HEPCAT
two-body measurement. At 500 GeV the tagged pair must satisfy
`|cos(theta)| < 0.8` in its rest frame. The photon or gluon energy
must be at most 10 GeV in the incident center-of-mass frame. Both
incident particles are fixed, with zero widths and no parton densities.
Use the same massive electroweak UFO, on-shell inputs and fixed scale
`mu = MZ` as in `../../native-neutral`.

From the repository root, point `MG` at a built MG5_aMC tree, `UFO`
at the massive loop model, and `hosts` at the root containing one
directory per HEPCAT integration with `inputs.json` and `rates.tsv`.
Use a fresh numeric run identifier under the native directory.
The physical channel indices differ from the native correction indices.
Use the latter for the two muon examples below.

~~~sh
driver="$PWD/tests/SM-1-loop-inventory/scattering/nu-fks/transfer.py"
out="$PWD/tests/results/nu-transfer"
python3 -B "$driver" --channels
python3 -B "$driver" --list
for i in 0 1
do
  python3 -B "$driver" --index "$i" --work "$out/native/1/$i" \
    --mg "$MG" --ufo "$UFO" --points 32768 --grid 2048
done
python3 -B "$driver" --report --work "$out/native" --hosts "$hosts" \
  --output "$out/report"
~~~

The driver loads no HEPCAT amplitudes or integration weights. MadLoop
evaluates the virtual correction in the scattering channel. The local
interference uses the independent on-shell input variations from
`../inclusive_ct.py`. For the charged mass `m` and spacelike transfer
`t`, the left and right diagonal weights are `(s - m^2)^2` and
`(u - m^2)^2`. Interchange them when exactly one incident particle
is conjugated. The mixed weight is `m^2 t`. Differentiating the two
chiral couplings and the neutral denominator gives the local variation
in `variation.f`. The charged fermion's color multiplicity cancels its
initial average. The reference checks the Born normalization and
reorders the two final slots if MG permutes the daughters. The combined
rate restores the single active incident neutrino helicity with a
factor of two. Raw rates in `orders.tsv` retain the MG average.

The fixed-beam phase-space and small-mass safeguards are shared with
the other massive native tests. The audit requires both radiation
sectors, both soft tests, all 20 pole checks, the requested cuts, and
a complete MINT run. Use `--require-complete` for the whole inventory.
A comparison beyond three combined statistical errors is flagged for
review. Retain raw runs and seeds to diagnose any such discrepancy.

To run both HEPCAT hosts for one row from the physical channel list,
use the commands in the [user guide](../../../../Documentation/Source/SM-neutral-pair.md#elastic-scattering-of-a-neutrino-on-a-charged-fermion).
For a full survey the following wrapper calls the same unmodified
exported programs and saves the original manifests, rates and signed
components in the numbered directory. Use an empty project path each
time. The index here is a physical channel, not a correction order.

~~~sh
python3 -B tests/SM-1-loop-inventory/scattering/nu-fks/hosts.py \
  --index 0 --build "$b" --calchep "$CH" --madgraph "$MG" --spinas "$SP" \
  --project "$out/project-0" --records "$out/hosts"
~~~
