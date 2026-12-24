# Charge-changing elastic transfers

These are the 120 reactions between two different weak doublets.
The 24 purely leptonic reactions need
electroweak corrections only. The 72 semileptonic and 24 quark
reactions also have a QCD correction. This gives 216 native
integrations. `weak_channels.py` enumerates the physical beam order and
`weak_rate.py --list` gives the integration indices.

For each channel the local variation retains the vector term and all
four products of masses at the ends of the two currents. In particular,
vary the two Yukawa couplings independently. The order of MadFKS's final
particles is checked directly against the native code. Native Born and
virtual terms average over both spins of each beam and over colors.
The color sums cancel the color averages. Restore the physical factor of
two per initial neutrino or antineutrino once in the comparison. Include
the Born term in the EW integration and omit it in the QCD integration.

Use the local MG5_aMC 3.8.1 installation and the matching massive model
for the independent native calculation. Set `hosts` to the directory of
HEPCAT per-channel exports. Run these commands from the repository root.

~~~sh
driver="$PWD/tests/SM-1-loop-inventory/scattering/weak-fks/weak_rate.py"
out="$PWD/tests/results/weak-transfer"
python3 -B "$driver" --channels
python3 -B "$driver" --list
for i in 0 1 3 48 49 202 203
do
  python3 -B "$driver" --index "$i" --mg "$MG" --ufo "$UFO" \
    --work "$out/native/1/$i" --grid 2048 --points 32768 --exponent 13
done
python3 -B "$driver" --report --work "$out/native" \
    --hosts "$hosts" --output "$out/report"
~~~

Change the loop to indices 0 through 215 for full coverage. Add
`--require-complete` to the final report to reject missing comparisons.
The calculation uses fixed beams at 500 GeV, scale MZ, zero widths, no
PDFs, and model masses. Require both tags within absolute cosine 0.8
in their rest frame and veto photons or gluons above 10 GeV in the
initial center-of-mass frame. The angular integration parameter
`--exponent` does not change these cuts. For every native contribution
the report checks the full pole and soft tests, emitted particle slots,
measurement, model, local variation and completed signed MINT estimate.
`check_weak.py` separately tests the generated shifts at three energies
and angles with varying scales against the helicity projections.
