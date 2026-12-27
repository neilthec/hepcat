# Charged W scattering

The seven production channels in the model-1 inventory use the usual
[charged-boson checks](../../../checks/charged-boson-madloop/).
This directory covers the other 26 physical reactions. Eighteen have a
single W and a neutral boson on each side, six have opposite-sign
W beams and a neutral final pair, and two have same-sign W beams.
Reordering identical particles or changing the beam axis does not
define a different reaction.

For a direct comparison of $\gamma W^+ \to \gamma W^+$ run the following
commands from the repository root. Use absolute paths for the one-loop
build in `b`, SPINAS in `spinas`, MG5_aMC 3.8.1 in `mg`, and the matching
`loop_qcd_qed_sm` distribution in `ufo`. The HEPCAT build needs
`HEPCAT_SM_PAIR=ON` and the quadruple COLLIER bridge. The Python tests
require mpmath.

~~~sh
program="$PWD/tests/SM-1-loop-inventory/scattering/w-transfer"
python3 -B "$program/compare.py" --list
out="$PWD/tests/results/w-points"
mkdir -p "$out/point-1"
i=0
mkdir "$out/point-1/$i"
(
    cd "$out/point-1/$i" &&
    python3 -B "$program/compare.py" "$i" --mg "$mg" --ufo "$ufo" \
        --build "$b" --spinas "$spinas" &&
    touch complete
)
python3 -B "$program/report.py" "$out" --output "$out/w-points.tsv"
~~~

Repeat in new empty directories for the desired indices from 0 to 25.
The report accepts the default 16 angles at 500 GeV and $|\cos\theta|<0.8$.
Use `--require-complete` with `report.py` for a full sweep. The inventory
accepts the resulting file with `coverage_report.py --w-points`.

Each test exports a fresh SPINAS project with `--require-crossing`.
This checks the requested beams against the physical project before
compiling any code. To test all 26 project descriptors and representative
symbolic exports use `python3 -B "$program/projects.py" --build "$b"`.
The
[client](point.cpp) passes the actual ordered physical state to its
charged-boson kernel. MadLoop generates that same physical reaction
independently, with the correct initial average and identical-state
divisor. We remove the latter from the MadLoop real components before
comparing to SPINAS. The independent phase probe precedes this divisor.
We use the same external shell treatment and on-shell local subtractions
as in the production checks. The changes of slot for the counterterms
also apply to the pair invariants. In particular, a neutral pair invariant
need not be the center-of-mass energy squared.

`reference.tsv` and `spinas.txt` give the Born square and the complex
pole and finite terms of $2B^*V$ for each physical helicity. The four
labels equal to 9 mark the spin average. `points.tsv` reports the largest
difference divided by the spin-averaged Born square. The bound is
$2\times 10^{-8}$. The double pole vanishes since all charged external
particles are massive. The real photon contribution and integrated
counterterms are separate checks. These point tests alone establish
no cross-section comparison.

For a reference-only diagnostic use `--reference-only` in an empty
directory and omit `--spinas` and `--build`. It cannot populate the
comparison report. Retain `virtual.log`, `virtual.raw`, `process.tsv`
from the exported client, and the point tables when removing temporary
builds.

## Integrated rates

Use the same index for the independent native MadFKS integration and
the public HEPCAT export. The example below uses a fresh working tree
for each, fixed beams at 500 GeV, zero widths, and the model-1 masses.

~~~sh
out="$PWD/tests/results/w-integrals"
i=0
mkdir -p "$out/hosts/$i"
python3 -B "$program/test_shift.py"
python3 -B "$program/fks.py" --index "$i" --mg "$mg" --ufo "$ufo" \
    --work "$out/native/1/$i" --grid 2048 --points 32768
(
    cd "$out/hosts/$i" &&
    python3 -B "$program/hosts.py" "$i" --madgraph "$mg" --calchep "$ch" \
        --build "$b" --spinas "$spinas"
)
python3 -B "$program/fks.py" --report --work "$out/native" \
    --hosts "$out/hosts" --output "$out/report"
~~~

Use the absolute CalcHEP path for `ch`. The public `run_hosts.py`
runs in both hosts with the new SPINAS project. The scripts agree on
two hard outgoing particles, the same polar acceptance in their rest
frame and unresolved photon energy below 10 GeV in the incident CM.
The identical-particle divisor applies to fully integrated rates.
With a hard photon in the final state its energy distinguishes it from
a vetoed photon, independent of the ordering in the real event.

To sample both ends of the accepted angular interval more often, add
`--angular-map poles` to `hosts.py`. The wrapper passes this option to
the exported `run_hosts.py`. Use a new directory and keep the same cuts.
A second run with the same seed tests the sampling change but is
statistically correlated with the first. Use independent seeds and
the same map for the two surveys in a confirmation.

The default uses one CPU. With 16 CPUs, for example, pass
`--survey-workers 4 --spin-workers 4` to run both signed components
of each host concurrently and evaluate four spin projections at a time.

For two identical outgoing charged particles, MadFKS integrates a
single final-state photon sector including its multiplicity. The two
incident legs remain distinct. For example, $W^+W^+\to W^+W^+$ has
three sectors. One represents each beam and the third represents
either outgoing $W^+$. All three photon partner lists must still contain
all four charged legs. The audit checks these lists, the sector
representatives, the native soft tests and the Born and virtual
divisor $3\times3\times2!=18$. The identical-state factor already
enters the native calculation. Do not multiply the result by two.
Run `python3 -B "$program/test_sectors.py"` to test those checks.

MadFKS performs its own phase-space sampling, subtraction and
integration. The reference uses the same model-1 input conversion
as the seven production reactions. The [conversion test](test_shift.py)
compares the Fortran insertion with the explicit sum over physical
spins at one angle per reaction, both with the declared order and with
the two pairs swapped internally. The native audit checks both soft
and pole tests, sectors, symmetry factors and cuts. Use `--require-complete`
on the report to require all 26 comparisons. A pull above three in
absolute value is marked for review. The optional `--ufo` in
`hosts.py` runs an extra comparison with common subtraction and does
not replace the independent MadFKS calculation.
