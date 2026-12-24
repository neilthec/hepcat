# Native MadFKS validation for Compton scattering

The 162 neutral channels use one of A, Z and h in each boson slot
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

## Charged weak crossings

Add `--charged` to the listing, generation and reporting commands. Use a
separate output directory for this inventory. It contains 144 reactions
with one W and a photon, Z or Higgs, in both directions, plus 48 elastic
W reactions. Both W charges and the three diagonal doublets of each kind
are included. Indices 0 through 287 give 192 EW contributions and 96 QCD
corrections. The counterterm uses the same ordered open line and boson
exchanges as the independent weak pair reference. Its external momenta
and polarization states are evaluated in the specified scattering region.
The report restores the one active incoming neutrino spin after checking
the native two-spin average. The denominator evaluation below is applied to external fermions and
the matched vector and scalar poles in channels with radiating W bosons.

## Incident gluon

Use `--gluon` with a third output directory. The 48 processes have an
incoming gluon and quark or antiquark, with A, Z, h or W in the final
state. Indices 0 through 95 alternate Born plus QCD and EW correction.
The initial spin and color divisor is 96. The generator uses the
two-component open-line counterterm, the same massive quark rational
terms as the pair reference and the six-flavor MSbar coupling at MZ.

For QCD a gluon parallel to the incoming gluon requires the collinear
subtraction. The first beam uses the native nonprojected mapping with
a massive spectator. At collinearity the retaining fraction is
`z = 1 - E_radiated / E_beam_gluon`. The massive incident quark has
only a soft singularity and uses the fixed-energy recoil. The audit
rebuilds both private mappings and requires the native collinear,
soft, and pole tests. The same cuts apply in both calculations.
These fixed-parton coefficients do not include a PDF convolution.

Run `python3 -B check_vectors.py` and
`python3 -B check_vectors.py --gluon` to compare the compiled Born
and local variations with the independently oriented signed probes.
They cover both daughter orderings at three choices of energy, angle and
scales, for 864 and 288 comparisons respectively. Use the full
integration settings above for rates. Short jobs with very small
adaptive grids serve only to test generation and execution.

## Replaying soft tests

A nominally passed native sector can contain individual soft-limit
failures. Inspect the recorded fractions as well as the sector verdict.
For an original project whose vector denominators still subtract
two large squares, replay the same soft tests on a temporary copy

~~~sh
python3 -B vector_soft.py "$project" "$out/soft-check" --pairs 1
~~~

Here `$project` contains `test_ME_input.txt` and the generated
`SubProcesses`. Set `--pairs` to the number of distinct external W
and outgoing photon pairs. For a radiating initial gluon, use
`--pairs 1 --gluon`. The script first reproduces the original failure
counts with the saved seed, then tests the identical draws with
the on-shell external denominator. It retains the native convergence
criterion. The signed denominator for emission of a null k from an
external on-shell p is

```
± (k⁰/p⁰) [m² + |p⃗ − k⃗ p⁰/k⁰|²]
```

The sign is positive for outgoing emitters. The same expression is
used for the associated scalar contribution to W radiation. Production
for the vector Compton channels uses this evaluation from the start,
preserving the generated numerators.

All diagrams in a real matrix element contribute in each FKS sector.
An incoming W pole must therefore be treated even when only a final
lepton sector failed. In five-vector real matrix elements ALOHA can
also construct the same W pole from the three complementary legs
at a quartic vertex. Momentum conservation gives the opposite
momentum through that line. Its square is unchanged, so the same
on-shell formula applies to the complementary denominator too.
For gluon scattering with one extra gluon, there are six initial-final
and three final-final pairs. The same identity holds for each color
term at the four-gluon vertex. The initial-initial pair has fixed
positive invariant mass and needs no change.


Use `python3 -B vector_soft.py "$project" "$out/recoil" --recoil` on
a project predating the stable final recoil. In the massive emission
map let `j` and `r` denote squared masses of the emitter and spectator.
The difference `s+r-j-sqrt(lambda(s,r,j))` loses precision for a light
spectator. Multiplication by the conjugate sum gives `4sr`. Thus a
stable boost uses

~~~text
exp(y) = 2 sqrt(s) (E_rec + |p_rec|) / (s + r - j + sqrt(lambda(s,r,j)))
~~~

The original subtraction and this ratio have the same analytic limit.
The replay uses private copies and keeps the original failures and
momenta in `baseline.fort.77` and `baseline.fort.78` when present.

## Keeping soft diagnostics separate from cross sections

Use the native audit table and original run directories to select
every flagged summed soft test. The replay works outside the saved
project and never substitutes a different sample for a failed trial.

```sh
python3 -B soft_replay.py --orders "$audit/orders.tsv" "$runs" \
    --archive "$diagnostics" --run > "$diagnostics.tsv"
```

Repeat `--orders` with more pairs of paths in the same invocation.
Include `--include-split` to scan the saved native logs for misses
confined to one perturbative order or one collinear test, even when
the summed soft test has no misses.
Use the same paths without `--run` to verify the archives only. The
script refuses to overwrite stored evidence. It verifies the saved
seed, the original failure counts by order and sector, the requested
100 trials per limit, and the corrected counts including collinear
checks where present. Missing or altered diagnostics remain
unverified. An entry marked `resolved` is a limit check alone. Its
reported cross section still comes from the original integral until
a new integration is performed.

For an archive made before vector denominators were stabilized, use
`--follow-up FURTHER_DIRECTORY` to record a second control on the
original draws. Only a verified first replay marked `review` can
receive a follow-up. Its path and both original replay counts stay in
the table. Neither archive changes the observed integration result.

For a separate check of the vector denominator at identical physical
momenta, run the vector control with `--compare-real` on a fresh
directory. For example,

~~~sh
python3 -B vector_soft.py "$project" "$out/pairs" --pairs 4 --compare-real
python3 -B vector_soft.py "$gg" "$out/jets" --pairs 9 --gluon-jets --compare-real
~~~

These compare the two native real matrix elements times the same FKS
weight at the first point of every soft and collinear sequence. The
largest relative change, median change and the sum of absolute changes
divided by the sum of absolute original weights are reported.
The comparison requires all momenta, the Jacobian and both FKS variables
to match exactly as stored. Both logs and `real-control.tsv` remain in
the fresh directory. For this reason the optional change of recoil
map cannot be combined with `--compare-real`.

At 500 GeV, with native seed 32, the W pair elastic check covered
400 draws. Its maximum and weighted changes were $1.83 \times 10^{-11}$
and $2.30 \times 10^{-14}$. The gluon elastic check covered 600 draws,
with corresponding changes $9.84 \times 10^{-11}$ and
$1.83 \times 10^{-13}$. The original two W soft misses, two gluon
soft misses and one gluon collinear miss disappeared on these same
trajectories with the unmodified MadFKS convergence test. This is a
real-emission stability check. It does not replace the original
integrated rate.

For two representative checks, the original and stabilized calculations
were integrated separately with matched seeds. For the e U elastic QED
coefficient the change was 0.0000105 pb with a 0.0253 pb integration
error. For the first weak-partner quark transfer the full mixed-order
change was 0.0719 pb with a 12.369 pb error. These are numerical controls
on those two calculations, with no assumption about the others.
