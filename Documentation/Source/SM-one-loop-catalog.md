# Finding a Standard Model one-loop amplitude

Start with the all-incoming particle names from **model 1**. For example,
the family for a photon and a Z scattering into a W pair is `A W+ W- Z`.
Pass the fields directly to `construct_one_loop` or the `hepcat-loop` command.
These tables document how we tested each family.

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

To find the export and run options for a particular choice of beams,
generate [the reaction table](../../tests/SM-1-loop-inventory/scattering/README.md).
It covers 1,553 physical reactions. There are 1,262 direct exports with
`--require-crossing` and 271 additional orderings selected with
`--physical-order` on the exported `run_hosts.py`. The remaining 20
are zero controls. The table identifies how to run the calculation.
Numerical comparisons are recorded in a separate report.

## Build and inspect

Use a [binary128 COLLIER build](SM-pair-integrals.md) and the matching
SPINAS checkout. From the HEPCAT root, with `COLLIER_ROOT` set to the
directory with the library and `modules/collier.mod`, run

~~~sh
b=tests/results/sm-loops
cmake -S csource -B "$b" -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=ON \
  -DHEPCAT_SM_PAIR=ON -DHEPCAT_QED_NLO=ON -DHEPCAT_COLLIER_QUAD=ON \
  -DCOLLIER_ROOT="$COLLIER_ROOT" -DSPINAS_ROOT="$PWD/../spinas"
cmake --build "$b" --parallel 2 --target hepcat-loop hepcat-sm-loop hepcat-loop-formulas \
    hepcat-sm-loop-inventory test_loop_list test_sm_loop_list_hosts
ctest --test-dir "$b" -R '^sm_loop_(inventory|evidence|list|list_cli|list_hosts|list_comparison)$' --output-on-failure
~~~

The four-Higgs tests use the shared numerical library enabled by
`HEPCAT_QED_NLO`. The evidence test requires Python 3. It enumerates the
families again and checks for missing regression inputs. To repeat the
numerical comparisons, build the corresponding test executables and run
the commands below.

For fixed-energy two-body scattering with an infrared-finite event
weight, the exported `run_hosts.py --angular` also provides
[deterministic angular integration](SM-loop-hosts.md#deterministic-angular-integration).
Use a Monte Carlo survey for observables that include real radiation.

## Select the beams for a comparison

The family label alone leaves the choice of incident particles open.
For example, photon fusion into a charged pair and Compton scattering
belong to the same family. Their flux, phase space and radiation differ.
The CLI prints the physical reaction for the default integration when
writing a four-point project. To require the first two all-incoming labels
as the two beams, run

~~~sh
"$b/hepcat-loop" models A A E e --spinas tests/results/photon-pair --require-crossing
~~~

The order within each pair can change. Use the physical order in
`integration.json` for the scattering angle. With `--require-crossing` a
missing host or a different pair of incident particles stops the command
before it writes a project. Without this option the CLI warns about
different beams and still exports the family. The [crossing inventory](../../tests/SM-1-loop-inventory/scattering/)
checks every model-1 beam pair independently.

For two distinct charged-lepton pairs or two distinct quark pairs,
`--require-crossing` selects the incident pair **before** symbolic sewing
and SPINAS generation. For example, `m M E e` with this option gives
`m M -> e E`. The unflagged family representative has an electron beam.
The inverse calculation uses the muon mass on the incident legs and
constructs the corresponding spin projections, flux and radiation.
For two charged quark currents, the same option selects the direction
of the charge transfer. For example, `d U S c` selects `d U -> s C`.
For elastic scattering of two leptons or a lepton and a quark,
`--require-crossing` selects the [physical transfer](SM-neutral-pair.md).
For example, `m e M E` gives `e m -> e m`. With distinct quark
doublets, `u S U s` gives `u S -> u S` with the
[singlet and octet projections](SM-quark-pair.md) on the two
scattered lines. See also the
[inverse comparisons](../../tests/SM-1-loop-inventory/scattering/inverse.md).

For charge transfer between two different weak doublets both daughters
change flavor. Give all four labels as incoming. For example, to calculate
an electron neutrino and a bottom quark going to an electron and a top
quark, run the following from the checkout with a fresh output directory.
The three environment variables name the SPINAS, CalcHEP and MadGraph
installations.

~~~sh
b=tests/results/sm-ir
out=tests/results/ne-bottom
"$b/hepcat-loop" models ne b E T --require-crossing --list --spinas "$out"
python3 "$out/run_hosts.py" --build "$b" --models models --spinas "$SP" \
    --calchep "$CH" --madgraph "$MG" --roots 500 --cut .8 --radiation-fraction .04
~~~

The `weaktransfer` projections are in `process.tsv`. The model fixes the
partner on each line. Each massless neutrino has only its active helicity.
For the 72 lepton-quark transfers the color sum cancels the initial color
average. For the 24 four-quark transfers keep both the singlet and octet
amplitudes. The remaining 24 transfers are leptonic. The exported
integrators use the physical initial flux and the new outgoing masses.
With this veto we integrate a signed fixed-order prediction. A veto
far below the beam energy can give a large negative correction.

For quark annihilation into leptons and quark scattering with an
incident gluon, the same commands select the initial color average
and the radiation from those initial particles. For example,

~~~sh
"$b/hepcat-loop" models u U E e --require-crossing --list --spinas tests/results/up-electron
"$b/hepcat-loop" models G u A U --require-crossing --list --spinas tests/results/gluon-up
~~~

The final particles are $e^- e^+$ and $\gamma u$, respectively.
Run the generated host script as below, changing the output directory.
Both examples include the electroweak and strong corrections. A reversed
process needs its own initial spin and color averages and subtraction.

For Compton scattering put the initial boson first, followed by the
incoming fermion, the crossed final boson and the crossed final fermion.
For example, to integrate $\gamma e^-\to\gamma e^-$ at 500 GeV,

~~~sh
out=tests/results/photon-electron
"$b/hepcat-loop" models A e A E --require-crossing --list --spinas "$out"
python3 "$out/run_hosts.py" --build "$b" --models models --spinas "$SP" \
    --calchep "$CH" --madgraph "$MG" --roots 500 --cut .8 --radiation-fraction .04
~~~

The physical order in `integration.json` is `A e A e`. The scattering
angle refers to the two bosons. The symbolic calculation forms both
external spinors in the physical center-of-mass frame. The momentum
through the neutral current is the difference of the two boson momenta.
The generated SPINAS client's `amp` takes its four spin arguments in
physical order. Compare the signed total and its sampling error with
the [independent MadFKS run](../../tests/SM-1-loop-inventory/scattering/compton-fks/README.md)
at the same energy, cuts and masses.

### Run scattering surveys on several CPUs

When each host integrates a single weight, add `--survey-workers 2`
to the exported `run_hosts.py` command to run CalcHEP and MadEvent
at the same time. For a loop-induced reaction with `--native-ufo`,
`--survey-workers 3` also starts the independent native MadGraph
survey in parallel. With just MadEvent and the native reference,
two workers suffice.

Each uses its own project directory. The comparison waits for the
requested surveys to finish and checks their inputs and MadLoop
stability records. The seed, cuts, and order of results in `rates.tsv`
are independent of how many workers you choose. Decays run serially.

For loop-induced scattering, add \`--native-workers 3\` to give the
independent MadGraph survey up to three CPUs. MadEvent can run groups
of channels concurrently. Each channel keeps its original grid and
iterations. This helps when several groups take substantial time.
A single group still uses one CPU. The default is one native worker.

For example, with both hosts and \`--survey-workers 3 --native-workers 3\`,
reserve five CPUs. Two run the HEPCAT integrations and three are available
to the native survey. Without \`--survey-workers\`, the two HEPCAT
integrations finish before the native survey starts, so three CPUs suffice.
The comparison checks the parallel survey against MadEvent's channel
list and rejects a missing or split grid.

#### Signed scattering weights

For a two-body scattering integral with two signed components, add
`--survey-workers 4` to the exported `run_hosts.py` command when you
have four CPUs available. Each host can integrate each component independently.
With both CalcHEP and MadEvent there are four tasks. With one host there are
two. The default runs one at a time. The option changes only the scheduling.
Each component uses the same random stream, cuts and sampling settings as
in the serial run.

Each live task needs memory and a working directory. If you also specify
`--spin-workers` for a supported process, allow for the product of the
two worker counts. A single unfinished component can use only one survey
worker. For a signed weight the reference runs after the host surveys.

### Sample forward and backward peaks

For scattering with a radiation veto or gluon jets, the default
`--angular-map linear` maps the host angle uniformly onto the accepted
interval. If exchange near either end dominates the rate, try
`--angular-map poles` with a fresh output directory. Both hosts then
sample more often near the angular cuts. A smooth distribution in the
middle of the interval can be more precise with the default map.

Write $c$ for the upper bound on $|\cos\theta|$ and $u$ for the host
cosine. The second option solves
$z/(1-z^2)=u c/(1-c^2)$ for the physical cosine $z$. Each weight
includes $dz/du$. This cancels the angular variation of a density
proportional to $(1-z)^{-2}+(1+z)^{-2}$. The cuts, spin sums and
normalization stay the same.

Use this option only for total rates with `--map-cut` and $0<c<1$.
Direct evaluations at supplied momenta and the independent reference
integral keep their own coordinates. Keep the same map when resuming a
run. For an independent confirmation also change the seed.

### Continue an interrupted integration

Some scattering weights are integrated as the difference of two positive
contributions. If the run stops between surveys, the exported program can
reuse completed contributions. Keep the original project and the same
HEPCAT build and host versions. The saved inputs do not identify the binaries.
Repeat the original command with two additional options, for example
`--resume-from "$out/integration" --output "$out/continued"`.
Use a fresh output directory. The old one stays intact.

The program checks the model inputs, beam order, cuts, seed and sampling
settings in inputs.json and reads complete surveys from components.tsv.
It records the reused contributions in resume.json, runs the missing ones
and recomputes the signed rates and errors. An unfinished survey starts
over. You can change `--survey-workers` on a resumed run. Only the missing
components are scheduled. To make an independent statistical check, start a fresh run with a
new seed and omit the resume option.

Keep `inputs.json`, `components.tsv` and `rates.tsv` together after each
signed integration. The [scattering audit](../../tests/SM-1-loop-inventory/scattering/README.md)
can check both random streams and recalculate each host's signed rate and
error from its components. For a native MadFKS confirmation, supply the
initial and repeat integration directories with `--madfks-hosts` on the
coverage command.

For a loop-induced process, check the MadLoop angular values and the
independent native integration separately. If only the integrated
comparison still fails after verifying the points, repeat the native
survey with `--precision quadruple` and preserve the original files.
The scattering audit's `--finite-native-precision` option checks the
matched surveys, including the actual precision of each grid. A
successful point comparison alone leaves the integrated test open.

For the earlier inverse muon annihilation example the C++ equivalent is
`construct_one_loop({"m","M","E","e"}, sm, loop_order::initial_pair)`
in namespace `hepcat`. This option requires a matching four-point host.
Inspect `projections()` for the actual momentum order within the pairs.
The default `loop_order::canonical` preserves the family convention.

## Construct a family in C++

Use the [one-loop interface](../../csource/one_loop.hpp) and link your
program with `hepcat_one_loop`. You only supply an all-incoming list and
the elementary model. For example, to calculate $gg\to Zh$,

~~~cpp
#include "hepcat.hpp"
#include <iostream>

int main() {
    const hepcat::model sm("models", 1);
    auto loop = hepcat::construct_one_loop({"G", "G", "Z", "h"}, sm);
    for (const auto& state : loop.projections())
        std::cout << state.key << '\n';
    auto a = loop.symbolic();
    std::cout << a.latex() << '\n';
    loop.write_formulas("tests/results/ggZh-formulas");
    loop.write_spinas("tests/results/ggZh");
}
~~~

Use bare `A` and `G`. A family identifies the external fields. It does
not impose a polarization, an incoherent sum, or a new analytic continuation.
The constructor reads the model's elementary interactions, enumerates the
amputated sewing products including composite branches and chooses the
two-component routines for this family. It uses neither validation data nor
a table of precomputed amplitudes. The integrated coefficients and
counterterms are implemented for model 1. A different theory needs its own
coefficients and renormalization prescription.

`loop.particles()` preserves your order. Each entry in `loop.projections()`
gives the formula's own `incoming` order, including crossed charges, and the
key identifying the spin, color or coupling component. `loop.symbolic(i)`
constructs one coefficient at a time. Its `expression` is an ordinary
`amp_expression`. Use `plain_text()`, `latex()` or `mathematica()` on the
coefficient to print large expressions with shared subexpressions intact.
`write_formulas` writes separate `.tex` and `.wl` files and an index for the
default projections. Do not sum these files. Some are alternative color
components or projections, and some give a total alongside its parts.

At four points `loop.symbolic(i, "xyLh")` selects a different spin state
of the same component. Read `spin_basis` in beam and daughter order for
the reported crossing. The linear polarizations are `x,y` on the two beams
and `t,y` on the outgoing vectors. `L` denotes the longitudinal state and
`h` the scalar. The signs select physical helicities for fermions and for the
two incident gluons in gluon fusion to leptons. Neutrinos have only their
allowed helicity. For instance, a transverse first gluon and a longitudinal
Z are allowed in this example. A longitudinal gluon is rejected.

The same functions are available through `hepcat-loop`. The executable
loads model 1 from the supplied directory. Choose a new output directory
for each export. Formula labels go to standard error when printing expressions.

~~~sh
"$b/hepcat-loop" models e E --list
"$b/hepcat-loop" models h A A --formulas "$b/decay-formulas"
"$b/hepcat-loop" models G G Z h --list
"$b/hepcat-loop" models G G Z h --spin xyLh --format latex
"$b/hepcat-loop" models G G Z h --spinas "$b/ggZh"
python3 "$b/ggZh/run_spinas.py" --build "$b" --spinas ../spinas
~~~

Use `--projection KEY` to select one of the default components listed by
`--list`. Use `--format mathematica` for HEPCAT syntax with mass rules.
The project always includes the numerical family. The `--spin` option
changes the printed coefficient only. The generated `process.tsv` identifies
the canonical order and each numerical client. Some clients print a table
that includes the requested entry. Other clients take the channel as an
argument. The launcher selects those arguments and runs any supplementary
client, for example the crossed W-pair calculation. Run from the HEPCAT root,
or pass `--models` as well. The matching HEPCAT and SPINAS sources and the
HEPCAT build must remain accessible.

For integrated rates, `integration.json` records availability and, when
applicable, the beams, model inputs, perturbative order and cuts. For
example, with `CH` and `MG` pointing to the two installations, run

~~~sh
"$b/hepcat-loop" models e E m M --spinas "$b/muons"
python3 "$b/muons/run_hosts.py" --build "$b" --spinas ../spinas \
  --calchep "$CH" --madgraph "$MG"
~~~

These two hosts integrate the **same HEPCAT amplitude**. For a separate
MadGraph integration with its own matrix element, start with the
[two-photon decay example](SM-loop-hosts.md#compare-integrated-rates-with-native-madgraph)
and supply `--native-ufo`. The charged-pair example above checks a different
observable, with real radiation included. The [radiation integrations](SM-loop-hosts.md#adding-real-radiation)
extend the particle-list workflow to all 291 nonzero four-point families
in their specified physical crossings. The observable and the coupling orders
vary across the families. In particular, the 45 inclusive fermion-pair
observables here include electroweak corrections. For the 36 with quarks
in the final state they omit the additional QCD correction. The program
explains an unavailable rate instead of
using a virtual contribution with an uncanceled infrared pole. You can still
calculate the symbolic projections and run the SPINAS client in this case.

## Inspect individual contributions

The original selector commands are still useful for isolating a particular
term. For example, one formula, the complete W pair export and its checks are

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

Read the selector and its table entry before interpreting the result.
The catalog includes regularized two-point functions, bare terms,
counterterms, projections and renormalized virtual amplitudes. For
example, `hhh.bare` and `hhh.ct` are the two contributions to `hhh.loop`.
Counting spin assignments in the inventory does not test every numerical
helicity amplitude. The symbolic pole audit examines the sample selectors
in their exported crossing. It checks angular pole locations, leaving
residues and cancellations to separate tests.

The single and double infrared poles of the virtual result remain explicit. A physical NLO rate generally also requires the
corresponding real radiation, subtraction and phase-space integration.
See [host integration](SM-loop-hosts.md) for the observable assigned
to the chosen crossing of each family, and the [197 radiation comparisons](../../tests/SM-1-loop-inventory/radiation-rates.tsv)
for the pointwise residuals and integrated results.
