## Independent native MadFKS cross sections

The 36 processes are direct fixed-parton annihilations. The fully
massive initial quark and antiquark radiate both photons and gluons.
Charged outgoing leptons also radiate photons. The beams use no PDFs.
In the incident center of mass veto emitted energy above 10 GeV at
500 GeV. Require the absolute cosine of a lepton in the pair rest
frame to be below 0.8. All widths vanish, and both scales equal MZ.

The generated native project includes the QED correction and Born term
for each reaction. A separate project gives the QCD correction without
Born. The local variations attach to direct massive neutral currents,
including the scalar and longitudinal parts, and use the color
contraction 3 and initial spin-color divisor 36. No HEPCAT matrix
elements enter the native calculation.

Set `MG` to MG5_aMC 3.8.1 and `UFO` to its matching massive loop model.
Set `hosts` to the parent of the user cross-section directories.
From this directory, the first two commands check the inventory and the
compiled insertions against the independent spin projections.

~~~sh
python3 -B test_native.py
python3 -B check_native.py
out="$(cd ../../.. && pwd)/results/qq-leptons"
python3 -B native_rate.py --list
for i in $(seq 0 71)
do
  python3 -B native_rate.py --index "$i" --mg "$MG" --ufo "$UFO" \
    --work "$out/native/1/$i" --grid 2048 --points 32768 --exponent 13
done
python3 -B native_rate.py --report --work "$out/native" --hosts "$hosts" \
  --require-complete --output "$out/report"
~~~

Keep generated projects through the audit. Use a new numeric run
directory when retrying. The audit checks each selected order's poles,
soft tests, cuts, parameters and MINT estimates before forming the
signed sum and comparing both public hosts.
