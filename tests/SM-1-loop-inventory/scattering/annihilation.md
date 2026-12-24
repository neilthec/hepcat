# Fermion beams producing two electroweak bosons

The scripts use the process labels of `../radiation-rates.tsv` as an
inventory. No rates or stored matrix elements enter either calculation.
The two index sets differ. Display both before running a particular row.

~~~sh
d="$PWD/tests/SM-1-loop-inventory/scattering"
python3 -B "$d/annihilation.py" --list
python3 -B "$d/annihilation-fks.py" --list
~~~

The first list has the 102 host indices. The second gives the 162
native indices, corresponding host indices, process and order.
The lepton channels have one electroweak correction each. For quark
beams we run two corrections independently with separate seeds, keep
the Born contribution in QCD alone, and combine the signed estimates.
These are fixed-energy massive parton results without PDFs.

For electron-positron annihilation into two photons, use host index 3
and MadFKS index 6. Supply absolute paths to a built HEPCAT loop
directory, SPINAS, MadGraph, CalcHEP and the matching massive UFO.
Start in a fresh output directory under `tests/results`.

~~~sh
out="$PWD"
mkdir -p hosts/3
(
  cd hosts/3
  python3 -B "$d/annihilation.py" 3 --build "$b" --spinas "$SP" \
    --madgraph "$MG" --calchep "$CH" --ufo "$UFO"
)
python3 -B "$d/annihilation-fks.py" --index 6 --mg "$MG" --ufo "$UFO" \
  --work "$out/native/1/6"
python3 -B "$d/annihilation-fks.py" --report --work "$out/native" \
  --hosts "$out/hosts" --output "$out/report"
python3 -B "$d/annihilation-points.py" "$out/hosts" > "$out/points.tsv"
~~~

The host run calls the public `run_hosts.py --physical-order` interface.
Omit `--ufo` to skip its matrix-element check. With the UFO, MadLoop
calculates the boson-beam process, then CPT relates its unpolarized
virtual coefficients to the requested order. MadGraph calculates the
three-body process with the requested beams. A separate check tests
pole cancellation and the soft approximation at two fixed angles.
The point report recomputes the differences and pole residuals from
the archived grids. It requires the raw boson-beam grid, the crossed
coefficients and all expected comparisons. Without them it reports the
row as pending or unverified. These samples do not prove equality or
certify convergence of the rates.

For a separate check of the two-body term with the fermion beams
specified directly, keep both the completed native project and the
exported host records from above. Run

~~~sh
python3 -B "$d/annihilation-direct.py" --index 3 --host "$out/hosts/3" \
    --native "$out/native/1" --quadruple --output "$out/direct-3.tsv"
~~~

The direct probe uses a temporary copy of the native project. It sets
the pole driver's scale and strong coupling to the fixed inputs of the
integration and supplies the exported scattering angles. It reads the
Born square, single pole and finite interference from MadLoop, treating
the EW and QCD orders separately before taking the sum. It restores
the identical-boson divisor for a point and uses one helicity per
incident neutrino. This check leaves the two integrated calculations
unchanged. Omit `--quadruple` to study native precision selection
on the same points in a separate file.

Give `coverage_report.py` both `--annihilation-points points.tsv` and
`--annihilation-direct direct-3.tsv`. Repeat the second option for each
reaction. The full crossing check requires all 102 direct grids and
does not count a reverse grid and a direct check twice.

The MadFKS run uses an independent MG5_aMC 3.8.1 export for the requested
beams including MadLoop, real matrix elements, FKS sectors, subtraction
and MINT. Only the independent local on-shell variations from
`../native-neutral` are evaluated by exchanging the beam and daughter
slots. The driver checks the incident average and Born divisor against
the generated files. As in the other massive fixed-beam checks, we keep
the initial species fixed, use massive recoil kinematics, restore the
massive light-quark rational interaction where required, and evaluate
the external fermion emission poles using their on-shell identities.
Every identical final photon can be the unresolved one. The measurement
requires two hard bosons, allows extra radiation up to 10 GeV at
500 GeV, and imposes the same pair-frame cut `|cos(theta)| < 0.8`.
Use `--require-complete` only for a full inventory. A missing row or
an unsuccessful native audit is not evidence of agreement.
