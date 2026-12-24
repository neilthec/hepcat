# Native MadFKS validation for neutral Compton scattering

The 162 physical channels use one of A, Z and h in each boson slot
and the same massive charged fermion or antifermion in each fermion
slot. Native generation uses the actual incoming and outgoing assignment.
The 270 integrations include one EW contribution with Born per channel
and a separate QCD correction for each of the 108 quark channels.
The comparison adds signed estimates and combines the independent
errors in quadrature. No HEPCAT amplitudes or integration weights
enter the independent reference.

Set `MG` to a local MG5_aMC 3.8.1 installation and `UFO` to the matching
massive loop model. Supply the path `hosts` containing one subdirectory
per channel of public integration results. From the repository root

~~~sh
driver="$PWD/tests/SM-1-loop-inventory/scattering/compton-fks/compton.py"
out="$PWD/tests/results/compton"
python3 -B "$driver" --channels
python3 -B "$driver" --list
for i in 0 6 7
do
  python3 -B "$driver" --index "$i" --mg "$MG" --ufo "$UFO" \
    --work "$out/native/1/$i" --grid 2048 --points 32768 --exponent 13
done
python3 -B "$driver" --report --work "$out/native" \
    --hosts "$hosts" --output "$out/report"
~~~

Indices 0, 6 and 7 cover photon-electron and photon-up scattering.
Use 0 through 269 for the full set. Add `--require-complete` for a strict
final report. Preserve the raw projects through the audit. It checks the
pole and soft tests, model inputs, local terms, spin and color averages,
executable cuts and signed MINT weights.

At 500 GeV require the hard tag pair to have absolute cosine below
0.8 in its rest frame. Extra photons and gluons may have up to 10 GeV
in the incident frame. In channels with an outgoing photon, check both
photon assignments by energy. No assignment depends on a slot label.
Native MadGraph divides the two-photon real weight by 2! and covers
both assignments, while the public calculation labels the soft photon
and integrates exactly one assignment. The two regions are disjoint
at these cuts. Recombination is disabled, the scale is MZ, widths are
zero and the calculation uses fixed beams without PDFs.

The local variation shares the neutral endpoint and exchange routines
with the boson-pair comparison. It projects the masses and polarization
states directly in this physical region. `check_compton.py` compares the
compiled local terms with independently oriented helicity projections
at three kinematics and scales. `test_compton.py` also checks the
Klein-Nishina Born result and identical-photon permutation symmetry.
