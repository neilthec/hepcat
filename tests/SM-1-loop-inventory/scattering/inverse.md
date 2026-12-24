# Inverse annihilation and negative charged currents

Three charged-lepton and fifteen neutral quark reactions have both an incoming
and an outgoing massive fermion-antifermion pair of distinct flavors.
These are the inverse of the representative annihilation reactions with
the same quantum numbers. The two incident particles are chosen before
constructing a spin amplitude. Quarks in the same doublet include the
charged-current contribution. A reversal keeps the invariant
$s$ and changes which masses enter the initial spinors, the flux, the
soft limits and the recoil phase space.

Six further reactions have a charged quark current on each side.
Specify $d_i\bar u_i\to d_j\bar u_j$ with $i\ne j$ by choosing the two
incident particles in this order. For example, use `d U S c` with
`--require-crossing` for `d U -> s C`. Both weak transitions, the
external spinors and the real radiation are evaluated in that order.

Six additional reactions pair an antineutrino with a charged lepton.
For example, `Ne e nm M` selects `Ne e -> Nm m`. The independent
reference evaluates both charged currents before restoring the external
leg order. Only the positive-helicity antineutrinos contribute. The
physical spin average divides by two. The native MadGraph process
includes both incoming spins in its flux, so the comparison multiplies
that native result by two after checking its averaging convention.

The remaining 18 reactions have a quark and an antiquark incident on
a charged current. For example, `u D Ne e` selects `u D -> ne E`. A
second command with `U d ne E` selects `U d -> Ne e`. Both QCD and
electromagnetic radiation from the massive incident quarks enter the
energy veto. The tagged final particles are leptons. MadFKS uses two
separate orders, with the Born contribution included once. The HEPCAT
hosts integrate the combined weight. The spin and color average uses
36 incident states.

## A single reaction

Use a build of [HEPCAT](../../../Documentation/Source/SM-one-loop-catalog.md)
with the SM one-loop integration targets enabled. Set the installation
variables for SPINAS, CalcHEP and MG5_aMC. From the HEPCAT root, run

~~~sh
d=tests/SM-1-loop-inventory/scattering
b=tests/results/sm-ir
out="$PWD/tests/results/inverse"
p="$out/muon"
"$b/hepcat-loop" models m M E e --list --spinas "$p" --require-crossing
python3 -B "$p/run_hosts.py" --build "$b" --models models --spinas "$SPINAS" \
  --calchep "$CALCHEP" --madgraph "$MG5" --points 128 --iterations 4 --seed 2124
~~~

Read the formula in all-incoming order in `process.tsv` and the physical
reaction in `integration.json`. In this case the latter is
`m M -> e E`. Both host integrations calculate the inclusive electroweak
cross section for a final pair mass above 400 GeV at 500 GeV. In the
quark case the default observable is the signed fixed-order sum with the
[energy veto and recoil cut](../native-neutral/veto.f). Keep the sign of
the total, including when a tight veto produces a large negative correction.

## Independent phase-space points

Use the [massive UFO](../../checks/sm-loop-madloop/README.md) for
`UFO`. The external spin states have physical momenta at 500 and 800
GeV, with cosines 0.4 and -0.27. Repeat each point at the two scales
$M_Z$ and $2 M_Z$. The three programs below use separate inputs.

* [Signed Feynman amplitudes](inverse-reference.py) regenerate each
  spin component in the new direction. The two shared libraries in
  `LIBS` are built as in the [reference instructions](../../checks/charged-pair-full-reference/README.md#replay).
  The shared integral library is COLLIER.
* The [charged-lepton probe](../../checks/charged-pair-full-madloop/currents.py)
  and [quark probe](../../checks/quark-pair-madloop/quark_pairs.py)
  generate independent MadLoop matrix elements. These give both
  real and imaginary projections of the interference with the tree
  amplitude for each spin and the spin average. Their parameter
  substitutions permute entire generations. The down-type beam with
  its up partner in the final state uses a separate MadLoop export.
* The C++ tests construct the HEPCAT amplitudes and compare the two
  reference grids. Signed color coefficients in the quark tests
  precede the coherent color sum used for the MadLoop comparison.
  Initial-state averages divide by 4 for charged leptons or 36 for quarks.

~~~sh
cmake --build "$b" --target test_sm_charged_pair_full test_sm_quark_pair test_sm_leptonic_current test_sm_semileptonic_current
checks="$PWD/tests/checks"
python3 -B "$d/inverse-reference.py" "$LIBS" "$out"
mkdir -p "$out"/{leptons,quark-pair-madloop,leptonic-current-reference,leptonic-current-madloop}
python3 -B "$checks/leptonic-current-reference/leptons.py" "$LIBS" \
    "$out/leptonic-current-reference/reference.csv" --conjugate
(cd "$out/leptonic-current-madloop" && python3 -B "$checks/leptonic-current-madloop/charged_current.py" \
    "$MG5" "$UFO" --conjugate)
(cd "$out/leptons" && python3 -B "$checks/charged-pair-full-madloop/currents.py" \
    "$MG5" "$UFO" --inverse)
(cd "$out/quark-pair-madloop" && python3 -B "$checks/quark-pair-madloop/quark_pairs.py" \
    "$MG5" "$UFO" --inverse)
mkdir -p "$out"/{semileptonic-current-reference,semileptonic-current-madloop}
python3 -B "$checks/semileptonic-current-reference/semileptons.py" "$LIBS" \
    "$out/semileptonic-current-reference" --inverse
(cd "$out/semileptonic-current-madloop" && python3 -B "$checks/semileptonic-current-madloop/semileptonic.py" \
    "$MG5" "$UFO" --inverse)
python3 -B "$d/inverse.py" counterterms --records "$out/leptons"
python3 -B "$d/inverse-points.py" --build "$b" --tables "$out" > "$out/points.tsv"
~~~

The [point driver](inverse-points.py) runs the C++ tests and reports
the largest scaled discrepancy for each process. To run one group,
select `--group leptons`, `--group partners`, `--group direct`, `--group charged`,
`--group currents` or `--group quark-currents`.
Each process requires four spin averages and either 16 fixed-spin records
with two antineutrinos, 32 with one massless neutrino or 64 with
four massive legs. The semileptonic check compares both EW and QCD
coefficients separately at each spin and at each average.
The counterterm test separately compiles and checks the local
variations over three scales for quarks and two scales for leptons.

The six negative lepton currents contribute 96 fixed spins and 24 averages.
The charged-lepton annihilation comparison requires 192 fixed spins and 12 averages.
The quark comparison requires 8,064 signed color and coupling projections,
1,344 fixed-spin interferences resolved by coupling power and 84 averages.

## Independent integration

Use the same [native prerequisites and physics inputs](../native-neutral/README.md).
The [driver](inverse.py) runs one reaction per invocation. The helper
`hosts` wraps the public commands above, including checks on the
crossing and provider. The helper `native` builds a separate MG5_aMC
project for fixed-order integration with MadFKS. The integration uses its
own generated tree, virtual, real and subtraction terms. The massive
electroweak counterterms and the four-quark scheme matching use the same
independent prescriptions as the direct reactions. All couplings, orders
and cuts must agree before comparing the signed totals. Use fresh
directories for each run.

~~~sh
python3 -B "$d/inverse.py" list
i=1
python3 -B "$d/inverse.py" hosts --index "$i" --project "$out/project-$i" \
  --records "$out/hosts" --build "$b" --spinas "$SPINAS" --mg "$MG5" \
  --calchep "$CALCHEP"
python3 -B "$d/inverse.py" native --index "$i" --work "$out/native/1/$i" \
  --mg "$MG5" --ufo "$UFO"
python3 -B "$d/inverse.py" report --work "$out/native" \
  --records "$out/hosts" --output "$out/summary"
~~~

Run the native integration for each index from 0 through 65. Run the hosts
for all indices from 0 through 29, then only the even indices from 30
through 64. The following odd index is the other perturbative order for
the same semileptonic reaction. Use a higher
numeric run directory for a new native attempt. The audit takes the
latest for each index, verifies the subprocess and cuts, and retains
the estimated errors and MadLoop status counts. Add `--require-complete`
to fail on missing data, failed audits or discrepancies exceeding three
combined integration errors. The host surveys have small sample counts.
Inspect the uncertainties and increase `--points` for precision runs.
