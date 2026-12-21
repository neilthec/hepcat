# Finding a Standard Model one-loop amplitude

Start with the all-incoming particle names from **model 1**. For example,
the family for a photon and a Z scattering into a W pair is `A W+ W- Z`.
Use a family name to locate all of the following in one row.

* [Two points](../../tests/SM-1-loop-inventory/two-point.tsv) gives the
  source of each coefficient or cancellation and its independent check.
  [Two-point export](SM-two-point.md) covers the complete list.
* [Three points](../../tests/SM-1-loop-inventory/three-point.tsv) distinguishes
  real decays, analytic continuations below threshold and null transfer.
* [Four points](../../tests/SM-1-loop-inventory/four-point.tsv) specifies the
  crossing tested and the coupling orders, source, generated client and
  independent comparisons. The numerical event routines use the incoming
  and outgoing order documented by each routine. Crossing a particle also
  changes its wave function.

The 20, 71 and 297 families include allowed spin and flavor configurations
that can cancel. The tables also retain 3, 13 and 37 color controls,
respectively. A single adjoint with only colorless partners cannot make a
singlet. Do not add these controls to the amplitude counts. At four points
we count an unordered particle family once, including when two different
crossings of it have been checked. Tree support is a separate question
from whether a particular tree helicity vanishes.

Every amplitude row includes a `sample_selector`. Copy one of the
space-separated keys into the formula command below to get a symbolic
example. A key selects one spin, coefficient or coupling order. Even a
vanishing spin can be meaningful. The [export test](../../tests/SM-1-loop-inventory/README.md#export-an-example-for-any-family)
regenerates the examples and checks the external mass rules.

## Build and inspect

Use a [binary128 COLLIER build](SM-pair-integrals.md) and the matching
SPINAS checkout. From the HEPCAT root, with `COLLIER_ROOT` set to the
directory with the library and `modules/collier.mod`, run

~~~sh
b=tests/results/sm-loops
cmake -S csource -B "$b" -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=ON \
  -DHEPCAT_SM_PAIR=ON -DHEPCAT_QED_NLO=ON -DHEPCAT_COLLIER_QUAD=ON \
  -DCOLLIER_ROOT="$COLLIER_ROOT" -DSPINAS_ROOT="$PWD/../spinas"
cmake --build "$b" --parallel 2 --target hepcat-sm-loop hepcat-loop-formulas hepcat-sm-loop-inventory
ctest --test-dir "$b" -R '^sm_loop_(inventory|evidence)$' --output-on-failure
~~~

The four-Higgs tests use the shared numerical library enabled by
`HEPCAT_QED_NLO`. The evidence test requires Python 3. It enumerates the
families again and checks for missing regression inputs. To repeat the
numerical comparisons, build the corresponding test executables and run
the commands below.

For example, one formula, the complete W pair export, and its checks are

~~~sh
"$b/hepcat-loop-formulas" models sm chargedboson.AZW+W-.xLtt.loop latex
"$b/hepcat-loop-formulas" models sm chargedboson.AZW+W-.xLtt.loop mathematica
"$b/hepcat-sm-loop" models charged-boson --spinas tests/results/charged
cmake --build "$b" --target test_sm_charged_boson
ctest --test-dir "$b" -R '^sm_charged_boson(_formula|_spinas)?$' --output-on-failure
~~~

For an individual spin assignment, `latex_compact()` and
`mathematica_compact()` act on a symbolic `amp_expression`. They keep
the mass and coupling names and the scalar or tensor integrals. A generated
project can also give a formula with an accompanying table of external spin
inputs. Use the table with that same formula. The SPINAS client links the
numerical HEPCAT library where the integral or event routines are required.

### Check the forward and backward limits

For $gg \to gZ$ and $hh \to hh$, generate a symbolic coefficient and the
SPINAS project for each process. Continue in the same shell after the build
above. Use fresh output directories for the two projects.

~~~sh
"$b/hepcat-loop-formulas" models sm gluoncurrent.gZ.xxty.f mathematica > "$b/gZ.wl"
"$b/hepcat-loop-formulas" models sm hhhh.loop latex > "$b/hhhh.tex"
"$b/hepcat-sm-loop" models gluon-current --spinas "$b/gZ"
"$b/hepcat-sm-loop" models four-higgs --spinas "$b/hhhh"
cmake --build "$b" --parallel 2 --target test_sm_four_higgs test_sm_gluon_current test_sm_pair_integrals
ctest --test-dir "$b" -R '^sm_(four_higgs_(reference|madloop|forward|spinas)|gluon_current(_formula|_spinas)?|pair_integrals)$' --output-on-failure
~~~

The tests recalculate the HEPCAT results and build fresh SPINAS clients.
They compare with the distributed reference data where available. The
exact endpoint checks use symmetry or continuity. See the [gluon](../../tests/checks/gluon-current-reference/README.md)
and [Higgs](../../tests/checks/closed-hhhh-reference/README.md) reference
instructions to regenerate the independent near-endpoint data. To check
denominator locations across the symbolic examples, run the
[angular audit](../../tests/SM-1-loop-inventory/README.md#review-denominators-in-the-symbolic-examples).

## Choose the calculation

| External particles | Examples and instructions |
| --- | --- |
| Two-point amplitudes | [SM self-energies and mixed products](SM-two-point.md), [on-shell shifts](SM-counterterms.md) |
| Three-point amplitudes | [Massive decays](SM-decay-current.md), [neutral decays](SM-neutral-decay.md), [Higgs](SM-radiative-higgs.md), [closed pairs](SM-closed-pair.md), [static moments](SM-static-moment.md), [color currents](SM-static-gluon.md) |
| Four colorless bosons | [Neutral products](SM-neutral-boson.md), [ZZ scattering](SM-neutral-elastic.md), [Higgs scattering](SM-four-Higgs.md), [W pairs](SM-charged-boson.md) |
| Four bosons with gluons | [Two](SM-gluon-fusion.md), [three](SM-gluon-current.md) or [four](SM-four-gluon.md) gluons |
| A fermion pair and two bosons | [Electroweak bosons](SM-boson-pair.md), [neutrino pairs](SM-neutrino-boson.md), [gluons and leptons](SM-gluon-lepton.md), [gluons and quarks](SM-gluon-quark.md) |
| Two fermion pairs | [Neutral currents](SM-neutral-pair.md), [elastic pairs](SM-elastic-pair.md), [leptons](SM-leptonic-current.md), [leptons and quarks](SM-semileptonic-current.md), [four quarks](SM-quark-pair.md) |

For a worked export and a comparison of the Wolfram and C++ results, see
[checking the two-boson examples](../../tests/checks/sm-boson-exports/README.md).

## Meaning of the checks

Use the actual model parameters, diagonal mixing and zero widths for the
model comparisons. Legacy light-mass limits have separate examples. A
signed coefficient comparison tests phase as well as magnitude. A MadLoop
interference tests the Born projection of the loop. When the tree vanishes,
look for the signed term or a leading loop square. The latter loses the
overall phase. The [closed vertices](../../tests/checks/closed-higgs-madloop/)
and [zero-transfer products](../../tests/checks/threshold-madloop/) use
generated MadLoop numerators with a separate reduction. Some comparisons
use a common integral library. Off-shell two-point terms can be tested
through their embedded contributions and through independent two-point
projections.

These are renormalized virtual amplitudes. The single and double infrared
poles remain explicit. A physical NLO rate generally also requires the
corresponding real radiation, subtraction and phase-space integration.
The [integrated examples](SM-loop-hosts.md) have a narrower scope.
