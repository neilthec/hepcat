# Native MadFKS tests with charged currents and exchange

These tests use a private MG5_aMC 3.8.1 copy for the Born term, MadLoop
virtuals, real matrix element, FKS sectors, subtraction and MINT
integration. The generated code receives independent physical-mass
counterterms. HEPCAT enters only through a separately run host comparison.

| Reaction | Number | Orders | Native integrations |
|---|---:|---|---:|
| A neutrino and its charged partner into another lepton doublet | 6 | EW | 6 |
| A neutrino and its charged partner into quarks, both charge choices | 18 | EW and QCD | 36 |
| Elastic charged lepton pair | 3 | EW | 3 |
| A neutrino pair into its charged partners | 3 | EW | 3 |

For the quark channels the QCD calculation includes the Born term.
The EW run contributes only the EW correction. The two jobs have
different seeds. Each native job uses a factor 4 in the incident spin
average, verified in the generated Born, virtual and radiation routines.
Converting to physical neutrino beams multiplies both the cross section
and its uncertainty by two per incoming neutrino or antineutrino.

## Check the local interference

The generator [current_ct.py](current_ct.py) and its [Fortran routine](current_ct.f)
differentiate the weak couplings, pole masses and external residues
with the external spinors held fixed. In a charged-current channel the
vector part and the two mass terms at the quark vertex have different
shifts. In elastic scattering the exchange amplitudes enter with the
relative fermion sign. All contributions interfere with the sum of the
Born terms before the spin sum.

With `--build` the check verifies the crossings and coupling orders of the
30 C++ integration exports. It compares the Born square, finite local interference and
single pole with independent spin projections at 500 and 800 GeV, at
scales $M_Z$ and $2M_Z$. It also swaps the daughters and applies a
transverse boost. MadGraph sometimes exchanges the two outgoing
particles, so the scattering angle must follow the selected particle.
The independent virtual checks are described for
[leptonic currents](../../checks/leptonic-current-madloop/),
[semileptonic currents](../../checks/semileptonic-current-madloop/),
[elastic pairs](../../checks/elastic-pair-madloop/) and
[charged exchange](../../checks/exchange-pair-madloop/).

~~~sh
d=tests/SM-1-loop-inventory/scattering
python3 -B "$d/current-check.py" --build tests/results/sm-loops
python3 -B "$d/current-fks.py" --list
~~~

## Integrate and compare

Use the [one-loop build](../../../Documentation/Source/SM-one-loop-catalog.md#build-and-inspect).
Set `MG5` to the MG5_aMC directory and `UFO` to the separate
[electroweak model](../../checks/sm-loop-madloop/README.md). Set
`SPINAS` and `CALCHEP` to their corresponding installations. Run from
the HEPCAT root. Start with one calculation, for example index 0.
The task IDs for the two hosts come from a different list.

~~~sh
out=tests/results/current-fks
i=0
python3 -B "$d/current-fks.py" --index "$i" --work "$out/native/1/$i" \
    --mg "$MG5" --ufo "$UFO"
python3 -B "$d/current-fks.py" --audit --index "$i" --work "$out/native/1/$i"

survey=tests/SM-1-loop-inventory/radiation-survey.py
python3 -B "$survey" --list | grep -E 'leptonic|elastic|exchangepair'
j=109
python3 -B "$survey" --index "$j" --benchmark --records "$out/hosts" --run-id 1 \
    --output "$out/project-$j" --build tests/results/sm-loops --spinas "$SPINAS" \
    --calchep "$CALCHEP" --madgraph "$MG5" --native-ufo "$UFO"
python3 -B "$d/current-fks.py" --report --work "$out/native" \
    --hosts "$out/hosts/reports/1" --output "$out/summary"
~~~

Choose a fresh directory for each task. For the complete comparison
run all 48 native jobs and the 30 matching entries from the radiation
survey. Add `--require-complete` to the report to fail on missing or
unverified jobs or a discrepancy above three combined errors.
A later native attempt uses a higher numeric directory in place of
`1`. The report checks the latest attempt for each index. It compares
signed rates after applying the spin factors.

Both calculations use the default radiation veto at 500 GeV. The
photon or gluon energy is at most 10 GeV. After boosting the two
tagged fermions to their common rest frame, the absolute cosine of
their angle with the beam axis is below 0.8. No jet recombination or
additional hard region enters this comparison. A negative vetoed
fixed-order correction must keep its sign in the sum. Passing twenty
pole tests and each soft test does not determine the integrated value.

## Numerical controls

In MG5_aMC 3.8.1 the generic scalar product in `kin_functions.f`
rounds absolute values below $10^{-6}$ to zero. In these units
$m_e^2=2.5\times 10^{-7}$, so the electron self term in the soft kernel
can disappear. The private [soft kernel](../native-neutral/ew_isr.py)
uses the on-shell scalar product evaluated without that floor. The phase
space and pole tests use the same mass values as the real matrix element.

A pilot with 256 requested samples per iteration can evaluate very few
virtual points. Use the `madloop_calls` and `mint_rejected` columns in
`orders.tsv` alongside the reported errors. The signed totals in that file
retain the native spin average. The comparison table reports physical
cross sections with the incident neutrino normalization restored.
