# Independent MadFKS check of two tagged jets in photon fusion

## Run both sides

Use the [one-loop build and dependencies](../../../Documentation/Source/SM-loop-hosts.md)
and an unused output path. From the HEPCAT root run

```sh
python3.11 tests/SM-1-loop-inventory/native-top/compare-jets.py \
    --build "$b" --spinas "$SP" --calchep "$CH" --madgraph "$MG" \
    --channels b c t --output tests/results/matched-jets
```

For all six masses use `--channels b c t s u d --replay` and a new output
directory. This generates new reference samples and new SPINAS exports.
Use `--collect --output DIR --channels b c t s u d` to recheck existing
signed samples in DIR. Missing evidence stops collection.

The [comparison](comparison.tsv) gives pb at 500 GeV, the physical tags
below and two HEPCAT separators. The 10 and 20 GeV runs use independent
seeds. Both integrate migrations below the separator and accepted events
above it. Across both choices, the 12 stock and 12 precision replay
comparisons differ by at most 1.45 combined sampling errors. Changing the
separator moves either host by at most 1.49 combined errors. Each flavour
uses one reference result for both hosts and separators. The two hosts
share the jet correction at a given separator. These comparisons are
correlated. The largest sampling errors occur at light masses.

The [massive incoming Higgs test](higgs-beams.md) records a separate
failed phase-space check with no usable native integral.

## Change only the measurement

To isolate the veto effect at the same coupling order, run

```sh
python3 tests/SM-1-loop-inventory/native-top/veto-change.py \
    --build "$b" --spinas "$SP" --flavour b --refine \
    --output tests/results/bottom-veto-change.tsv
```

Repeat for the other five letters. Each run constructs the model-1 SPINAS
weight, keeps Born plus QCD and integrates in two-angle strata. The
[matched veto study](veto-change.tsv) shows 64 angles and an independent
512-angle repeat with `--refine`. The cut on the radiated gluon is 10 GeV
for the veto. In the tagged selection the same energy is only a separator.
The change includes both directions of migration at low energies. Both
results use the same Born, virtual, integrated subtraction and low-energy
samples. Subtracting the stored finite change reproduces the veto. Its
uncertainty cancels in the veto and enters the tagged result once.

At this common order the veto gives negative results for b, c, s, d
and u. All six tagged results are positive. For example, the more
precise b calculation changes from −0.043349 ± 0.000014 pb to
+0.060457 ± 0.000093 pb. The 64-angle strange estimate moved by 4.07
combined sampling errors in the repeat. Its small initial error
underestimated the angular sensitivity. The 512-angle result agrees
with the separate MadFKS precision replay within 0.18 combined errors.
The largest difference between the six 512-angle runs and their MadFKS
counterparts is 2.11 combined errors for charm. These calculations use
separate samples from the two integration hosts.

## Run MadFKS alone

This validation uses MG5_aMC 3.8.1 and its own matrix elements, FKS sectors,
subtraction, maps, fjcore clustering and MINT integration. It does not import
HEPCAT. Run the three stock massive flavours from the repository root with
Python 3.11, GNU Make, gfortran and a working MG5_aMC installation.

```sh
python3 tests/SM-1-loop-inventory/native-top/run.py /path/to/MG5_aMC \
    --channels t b c --work tests/results/native-tagged-stock
```

To repeat the full set, including failed stock checks and the diagnostic
replays below, use an empty work directory. The driver works on a private copy,
runs one job at a time and keeps all run cards and logs there.

```sh
python3 tests/SM-1-loop-inventory/native-top/run.py /path/to/MG5_aMC \
    --replay --work tests/results/native-tagged-all
```

Running all flavours without `--replay` reports a nonzero exit if stock
MadFKS fails a pole test. An unmodified run never falls back to another
calculation silently. The replay flag generates separate process trees for
the controls. No change to the MG installation is required.

## Observable and inputs

Compute the sum of the Born cross section and its QCD correction for
`a a > Q Q~ [QCD]` at 250 GeV per unpolarized photon beam. No PDFs, beam
smearing, shower or decays enter. At this order only the produced quark and
gluons enter the QCD correction. The external charges and masses therefore
suffice to specify the flavour dependence. Use `loop_sm` for t and b and
`loop_sm-c_mass` for c. To test the lighter masses use the b field for d and
s and the massive c field for u, replacing the mass in the parameter card.
There is no Yukawa coupling in the selected order. This substitution must
not be assumed to work for other processes or perturbative orders.

The user hook [tagged.f](tagged.f) groups the two massive quarks and the
possible extra gluon using MG's anti-kT implementation with R = 0.4. Require
two distinct jets containing the quark and antiquark. Require pT at least
40 GeV and |cos θ| < 0.8 for each, using the jet momentum in the beam frame.
A third jet is unrestricted. In the soft limit the jet momenta approach
their Born values. In the collinear limit a quark and its radiated gluon
recombine. This is a partonic tagged-pair test at this order. In particular
the light-quark labels are theoretical tags. Experimental light-flavour
tagging and higher-order flavour safety require separate definitions.

Use e = 0.31333, g_s = 1.117, zero widths and fixed renormalization,
factorization and Ellis-Sexton scales of 80.385/sqrt(1-0.474²) GeV.
MadFKS runs alpha_s from 91.188 GeV in the no-PDF mode. The driver probes
that same interpolation to set the card input. It checks the printed
effective couplings and masses in the integration log, allowing for MG's
seven-significant-digit input conversion. The standalone pole test has
its own native scale. It is independent of the fixed scale in the integral.

The grid setting is 1,024 points for three iterations. The production
setting is 262,144 points for four iterations with seed 91000 + |PDG|.
The table takes the last, signed line from `res_1.txt`. The preceding
line is the integral of the absolute weights. The three stock samples
were first piloted with smaller statistics and the checked executables
reused with new grids and production seeds. The runner builds the
production executables directly.

## Reading the evidence

* [native.tsv](native.tsv) records the production results. Only rows marked
  `stock` are unmodified MadFKS calculations. Each row records the
  integrated process, the corresponding field, seed, reported error,
  pole and soft tests and MadLoop stability counters. A passing soft
  sector can still have individual trial failures. Their fractions are
  recorded for both sectors.
* [stock-failures.tsv](stock-failures.tsv) records the failures before
  integration. Each of s, d and u failed all 20 stock pole checks. The
  nonfinite count is a count of printed pole coefficients across coupling
  orders. Multiple entries can occur at one point.
* [controls.tsv](controls.tsv) records the logarithm-only diagnostic
  (`stable`) and an independent angular resolution check (`scan`).
  These controls must not be combined with the production estimates.

For masses m_i and m_j let v² = 1 - (m_i m_j / (p_i·p_j))². In the two
massive eikonal logarithms use

```text
log((1+v)/(1-v)) = 2 log((1+v) (p_i·p_j)/(m_i m_j)).
```

This avoids subtracting two nearly equal numbers. The b control changes
the unrounded stock result by less than 3 × 10⁻¹⁰ pb at the same seed.
For the light masses this restores the pole tests but does not by itself
give a converged integral.

The stock massive final-state map also excludes 1 - cos θ_qg below 10⁻⁶.
For a quark of energy E the angular scale m²/(2E²) can be much smaller.
The `resolved` replay changes the generated massive map's lower bound
to 10⁻¹³. It keeps the massive real and soft weights there, lowers the
angular guard in the sector weight to 10⁻¹⁵ and uses the same momentum
triangle to calculate sine and cosine without subtracting nearly equal
squares. The independent `scan` uses 10⁻¹², seed 92000 + |PDG| and
131,072 points for four iterations. Neither replay changes a matrix
element or relaxes any MadLoop or MadFKS acceptance criterion. These
are modified numerical implementations, so the light-flavour rows carry
a separate qualification. In particular the u integral has percent-level
Monte Carlo uncertainty even though all its virtual points were stable.

## Testing the cut

[check-tags.f90](check-tags.f90) tests the threshold, soft Born limit,
recombination, a free third jet, rejection of a gluon in place of a tag,
the angular cut and merged heavy tags. For an export built with the
bundled fjcore, run from the repository root. Replace `-lc++` with
`-lstdc++` for GNU C++ on Linux.

```sh
base=tests/SM-1-loop-inventory/native-top
work=tests/results/native-tagged-stock
proc="$work/aat/SubProcesses/P0_aa_ttx"
gfortran -I"$proc" "$base/tagged.f" "$base/check-tags.f90" \
    "$proc/fastjetfortran_madfks_core.o" "$proc/fjcore.o" -lc++ -o "$work/check-tags"
"$work/check-tags"
```
