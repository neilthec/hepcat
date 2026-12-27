# Physical crossings of finite model-1 scattering

The built-in `run_hosts.py --physical-order` flag takes physical labels
with the beams first. See the [host instructions](../../../Documentation/Source/SM-loop-hosts.md#choosing-the-beams-of-a-finite-two-body-process).
These are additional checks of the public interface. The primary surveys
remain in [finite-scattering](../finite-scattering). A loop-induced
cross section is the first nonzero rate in this calculation. A native
MadEvent survey of this rate uses MadLoop. It requires no real-emission
MadFKS calculation.

## Inverse and reordered channels

The following four smoke tests use a different seed and fresh exports.
Set `BUILD`, `SP`, `CH`, `MG` and `UFO` as in the
[primary survey](../finite-scattering/README.md#reproduction) and run
from the repository root.

```bash
out=$PWD/tests/results/finite-order
mkdir -p "$out"
run_crossed_survey() {
    local i=$1
    shift
    local project="$out/$i"
    "$BUILD/hepcat-loop" models "$1" "$2" "$3" "$4" --spinas "$project" || return 1
    shift 4
    python3 -B "$project/run_hosts.py" --physical-order "$@" --build "$BUILD" \
        --models "$PWD/models" --spinas "$SP" --calchep "$CH" --madgraph "$MG" \
        --native-ufo "$UFO" --roots 500 --cut 0.8 --seed "$((5821+i))" \
        --points 40 --iterations 3
}
run_crossed_survey 0 G G A A A A G G
run_crossed_survey 1 G G e E e E G G
run_crossed_survey 2 A A h h A h A h
run_crossed_survey 3 A Z ne Ne ne Ne A Z
```

For each result check `integration/inputs.json`,
`integration/rates.tsv`, `integration/native/madloop_status.tsv` and
`integration/native/comparison.tsv`. The statistical errors of these
small surveys can be large.

## Moving one neutral boson across the reaction

In the ten nonzero loop-induced neutral-boson families, eight beam
choices require sewing in a different physical region even after
allowing CPT and exchanges within either pair. The list below ignores
exchanges of the two beams or the two daughters. The incoming and
outgoing pairs still have distinct roles.

The ninth entry, `ZhZh`, has a Born term. The host uses the public
`--physical-order Z h Z h` option on the `Z Z h h` export. The reference
integrates the renormalized MadLoop interference on two angular grids.
There is no soft real-emission term in this neutral channel.

```bash
tool=$PWD/tests/SM-1-loop-inventory/finite-crossed
out=$PWD/tests/results/neutral-crossings
for key in AZAZ AZAh AhAZ AhAh AhZZ ZZAh AhZh ZhAh ZhZh; do
    for mode in host reference; do
        dir="$out/$mode-1/$key"
        mkdir -p "$dir"
        (cd "$dir" && python3 -B "$tool/neutral.py" "$mode" "$key" \
            --madgraph "$MG" --ufo "$UFO" --build "$BUILD" \
            --spinas "$SP" --calchep "$CH" && touch passed)
    done
done
python3 -B "$tool/match.py" "$out" --require-complete
```

Run individual commands in fresh directories. Use increasing run numbers
in place of `-1` for retries. The highest one takes precedence. Only
mark a directory with `passed` after a successful exit. This marks the
end of a run, independently of the physics comparison. Keep the small
TSV files, `inputs.json`, `passed` and the compact `native/` records for
the audit. For a native survey both the neutral and inverse tests save
`native/generate.mg5` so you can check the actual beam order and coupling
order requested from MadGraph. The generated project and MG build
directories are disposable.

The host command requests 40 points over three iterations per survey
with seed 6841 plus the zero-based index in this list. It invokes
`run_hosts.py` unmodified, including `--native-ufo`, then evaluates
the exported callback at the 24 Gauss-Legendre angles. The separate
reference command generates a fresh MadLoop probe with the same physical
species in order. The expected loop-class counts come from the canonical
multiset. Kinematics, initial spin counts and the identical-daughter
factor all use the actual order. The 500 GeV energy, acceptance
$|\cos\theta|<0.8$, scale, mass inputs, external-shell precision
corrections, quadrature and review levels follow the primary survey.
See `crossed.tsv` for the largest relative difference each process
showed at those angles, both quadratures, both HEPCAT rates, the native
MadEvent rate and the differences divided by the reported errors.

## Inverse processes

Of the 49 nonzero finite scattering benchmarks, six have the same species
in the two incoming and outgoing slots, up to ordering. For each remaining
case, interchange the two pairs, keeping the positive and negative
charges of each pair in the original display order. The host applies
CPT and restores the requested ordering. See the original indices
under [finite-scattering](../finite-scattering).

With three CPUs, add `--survey-workers 3` to `inverse.py`. The script
passes the option to the exported `run_hosts.py`. For loop-induced
scattering, this runs CalcHEP, MadEvent and the independent native
survey concurrently. With two workers the two hosts run concurrently
and the native survey follows. The default is one worker. The point
checks in the generated project still follow the integrations.

In the 33 channels with no Born contribution, the tests request an
independent native survey from the standard `--native-ufo` option. After
the survey the test checks the process in the MadGraph generation command
and in its generated `loop_matrix.f`. It then links a separate driver to
the generated MadLoop objects. The driver uses the same physical external
momenta, scale and strong coupling. This standalone call bypasses the
MadEvent evolution of the input coupling from 91.188 GeV, so it sets
$g_s=\sqrt{4\pi\alpha_s(\mu)}$ explicitly and checks its value.
The untouched native survey uses its normal scale evolution.

For the ten Born plus finite virtual rates, the comparison uses a
separate integration of the MadLoop interference. The driver generates
the actual inverse scattering direction. The local on-shell shifts
come from the independent validation drivers in `tests/checks`. For
neutrino flavors those drivers permute full generations with their masses
and Yukawa couplings. For bosons the shift can be evaluated on the
CPT-related Born spin basis. The additional code checks both the spin
sum at Born order and cancellation of the single pole before integrating.
There is no real-radiation or native MadFKS survey in this set.

The commands below request 40 proposals over three iterations from
each survey using seed $7821+i$ for the HEPCAT hosts. The launcher
selects a different seed for native MadEvent. These are integration
checks, with no guarantee on the precision achieved at that proposal
count. Run each index independently on the intended compute nodes.

```bash
tool=$PWD/tests/SM-1-loop-inventory/finite-crossed
out=$PWD/tests/results/neutral-crossings
for i in {1..7} {9..11} {13..42} 44 45 47; do
    dir="$out/inverse-1/$i"
    mkdir -p "$dir"
    (cd "$dir" && python3 -B "$tool/inverse.py" "$i" --build "$BUILD" \
        --spinas "$SP" --madgraph "$MG" --ufo "$UFO" --calchep "$CH" && touch passed)
done
for i in 10 {34..39} 44 45 47; do
    dir="$out/virtual-1/$i"
    mkdir -p "$dir"
    (cd "$dir" && python3 -B "$tool/finite_born.py" "$i" --madgraph "$MG" \
        --ufo "$UFO" && touch passed)
done
python3 -B "$tool/match_inverse.py" "$out" --require-complete
```

`inverse.tsv` separates the direct angle checks, quadrature and survey
pulls. The same CalcHEP unit conversion as in the canonical comparison
is reported alongside the original raw pull. Only the inverse rows with
a native loop-induced survey have columns for native samples, MadLoop
stability codes and the maximum absolute single and double pole
coefficients in the reported square.

### Neutrino beams

MG5_aMC surveys already select the physical incident helicity of each
neutrino or antineutrino through the run card. The native rates remain
exactly as reported by MadEvent. Standalone calls to the generated
unpolarized MadLoop function include two helicities per incident beam.
For a neutrino pair this leaves one populated choice out of four. The
test checks both compiled beam polarizations, the denominator including
the final-state factorial, the helicity average and the helicity table.
It then calls MadLoop separately for the active beam helicities and
sums over the daughters. The comparison uses the fixed-helicity sum.
The `unpolarized` column of `direct.tsv` retains the original MadLoop
average. The audit compares the two normalizations at every angle and
records both integrals, with the unselected one identified as
`native_unpolarized_16_pb`.

### Inverse null checks

For the six vanishing families, use the original generated SPINAS probes
and canonical MadLoop checks in [finite-scattering](../finite-scattering).
Generate a separate MadLoop reference for the opposite direction and
each physically distinct mixed crossing. Indices 49 to 54 are inverse
processes. Indices 55 and 56 denote `G A -> G h` and `G h -> G A`.
Indices 57 to 62 denote elastic scattering of a gluon against a
neutrino or antineutrino of each flavor, alternating particle and
antiparticle in the order `ne`, `nm`, `nl`.
The inverse calculation runs a full external spin sum with the loop
filter disabled, in quadruple precision. There is no integration survey
for the nulls, and no new inverse HEPCAT callback is implied.

```bash
tool=$PWD/tests/SM-1-loop-inventory/finite-crossed
base=$PWD/tests/results/finite-scattering
for i in {49..62}; do
    dir="$base/inversezero-1/$i"
    mkdir -p "$dir"
    (cd "$dir" && python3 -B "$tool/cross_zero.py" "$i" --madgraph "$MG" \
        --ufo "$UFO" && touch passed)
done
python3 -B "$tool/match_zero.py" "$base" --require-complete
```

Here `base` is the same directory that holds `zero-*` and `ml-*`.
The audit writes `inverse-zero.tsv` with the maximum residual over
each grid and the largest individual helicity contribution to the inverse.

## Spacelike gluon and boson scattering

The nine [gluon and boson orders](fusion.py) include both W charges
and both directions for the photon and Z or the Z and Higgs.
The two photon and Higgs orders have zero rate and are checked
separately. The two gluon legs enter with opposite energy signs
in the sewing, so their invariant is the momentum transfer.
Use an empty output directory and absolute installation paths.

```sh
tool=$PWD/tests/SM-1-loop-inventory/finite-crossed
out=$PWD/tests/results/gluon-boson-transfer
for i in $(seq 0 8); do
    dir=$out/transfer-1/$i
    mkdir -p "$dir"
    (cd "$dir" && python3 -B "$tool/fusion.py" run "$i" \
        --build "$BUILD" --spinas "$SP" --calchep "$CH" \
        --madgraph "$MG" --ufo "$UFO" && touch passed)
done
python3 -B "$tool/fusion.py" audit "$out" --require-complete
```

The table `transfer.tsv` compares both public hosts with a native
loop-induced MadEvent survey and 24 direct MadLoop angular probes.
There is no tree contribution for these processes, so no MadFKS
subtraction is needed at the leading loop-squared order.

## Elastic gluon and charged lepton

The same generated `G G e E` project can calculate `G e -> G e` and
`G E -> G E`. The scalar and axial terms use the gluon momentum
transfer $t$ instead of the incoming energy squared. With $r=t/m_q^2$
and $x+y\le1$, the two real moments are
\[
 I_0 = \int dx\,dy\,\frac{1}{1-rxy}
     = -\frac{2}{r}\operatorname{asinh}^2\!\frac{\sqrt{-r}}2,
 \qquad I_{xy} = \frac{I_0-1/2}{r}.
\]
The Taylor series at zero removes the small difference in the second
moment. Crossing one fermion changes the scalar spin factor to
$4m_\ell^2-t$ and the axial one to $-t$. The transverse structures have
vanishing interference in this spin sum. Averaging the incident gluon
and lepton gives 32 states. The export includes the expression for the
averaged square in LaTeX and Wolfram notation, in addition to the
original fusion formulas.

Indices 0 to 5 correspond to `e E m M l L`. The host seed is 12487 plus
the index. The 24 angles and the integration settings are the same as
for the inverse checks.

```bash
tool=$PWD/tests/SM-1-loop-inventory/finite-crossed
out=$PWD/tests/results/gluon-lepton
for i in {0..5}; do
    dir="$out/elastic-1/$i"
    mkdir -p "$dir"
    (cd "$dir" && python3 -B "$tool/lepton.py" run "$i" --build "$BUILD" \
        --spinas "$SP" --madgraph "$MG" --ufo "$UFO" --calchep "$CH" && touch passed)
done
python3 -B "$tool/lepton.py" audit "$out" --require-complete
```

## A higher-statistics native survey

An independent follow-up can test whether a rate discrepancy persists.
The following example uses a fresh seed and requests 600 points over
five iterations. The first result and its original status stay in
`inverse.tsv`. The table `follow.tsv` includes both results. A
`FOLLOWUP_AGREES` flag refers only to the precision replay.

```bash
tool=$PWD/tests/SM-1-loop-inventory/finite-crossed
out=$PWD/tests/results/neutral-crossings
i=27
source_dir="$out/inverse-1/$i"
dir="$out/follow-1/$i"
python3 -B csource/sm_loop_hosts/native_mg.py "$source_dir/inputs.json" \
    --madgraph "$MG" --ufo "$UFO" --seed "$((8981+i))" --points 600 \
    --iterations 5 --output "$dir" && touch "$dir/passed"
python3 -B "$tool/follow.py" "$out"
```

## Neutral boson scattering on a neutrino or antineutrino

The [54 physical orders](neutrino.py) are the product of three neutrino
flavors, two choices of particle or antiparticle, three incident bosons
and three outgoing bosons. Each rate uses a fresh public export.
For 36 loop-induced reactions run the native MadEvent survey with the
active neutrino beam helicity and compare the spin sums at 24 angles.
The remaining 18 have a tree contribution. Run their independent
[virtual check](neutrino_virtual.py) in a separate directory. The transfer
in the mass variation of the exchanged Z is spacelike. There is no
real photon subtraction for these neutral external particles.

~~~sh
tool=$PWD/tests/SM-1-loop-inventory/finite-crossed
out=$PWD/tests/results/nu-transfer
for i in $(seq 0 53); do
    dir=$out/transfer-1/$i
    mkdir -p "$dir"
    (cd "$dir" && python3 -B "$tool/neutrino.py" --index "$i" \
        --build "$BUILD" --spinas "$SP" --calchep "$CH" \
        --madgraph "$MG" --ufo "$UFO" && touch passed)
    case $((i % 18)) in
        8|9|10|11|14|15)
            dir=$out/transferml-1/$i
            mkdir -p "$dir"
            (cd "$dir" && python3 -B "$tool/neutrino_virtual.py" --index "$i" \
                --madgraph "$MG" --ufo "$UFO" && touch passed)
            ;;
    esac
done
python3 -B "$tool/neutrino.py" --report "$out"
~~~

Give absolute installation and build paths to the commands above.
Read `transfer.tsv`. A run that lacks either required table remains
incomplete. The separate point probe runs after the native integration.
It cannot change the survey. It sums only the physical helicity of
the neutrino, retaining the boson average. It also checks that the
unpolarized reference differs by the expected factor of two.

## Elastic gluon and charged lepton

The six beam choices use `G e`, `G E`, `G m`, `G M`, `G l`, `G L`.
Each fresh export includes the symbolic spacelike square. A first
automatic-precision native electron survey reported exceptional
MadLoop calls. The following independent survey uses fixed quadruple
precision. MadLoop does not compare orderings in this mode. Retain
`madloop_status.tsv` alongside the direct 24-angle comparison.
Use `--precision auto` to repeat the default rescue test separately.

```bash
tool=$PWD/tests/SM-1-loop-inventory/finite-crossed
out=$PWD/tests/results/gluon-lepton
for i in {0..5}; do
    dir=$out/elastic-1/$i
    mkdir -p "$dir"
    (cd "$dir" && python3 -B "$tool/lepton.py" run "$i" \
        --build "$BUILD" --spinas "$SP" --madgraph "$MG" --ufo "$UFO" \
        --calchep "$CH" && touch passed)
done
python3 -B "$tool/lepton.py" audit "$out" --require-complete
```

An independent higher-statistics native run uses the original inputs
and a distinct seed. For the gluon and tau example, keep the initial
survey and the follow-up in separate folders.

```bash
i=4
python3 -B csource/sm_loop_hosts/native_mg.py "$out/elastic-1/$i/inputs.json" \
    --madgraph "$MG" --ufo "$UFO" --seed "$((8981+i))" --precision quadruple \
    --points 120 --iterations 4 --output "$out/recheck-1/$i" && touch "$out/recheck-1/$i/passed"
python3 -B "$tool/follow.py" "$out" --lepton
```

## Two incoming neutrinos or antineutrinos

The 18 elastic channels comprise six with identical incoming particles
and twelve with two distinct generations. For distinct generations
we include all four assignments of lepton number. Each host reads the
original pair project, then requests the physical beam labels with
`--physical-order`. The same-flavor particle and antiparticle reaction
is already the original exchange-pair process.

The independent reference generates the requested beam order directly
in MadLoop. We retain the actual fermion masses in the loop, fix each
of the 16 helicity combinations and check that only the expected one
contributes. The native fixed-helicity result includes the identical
daughter divisor when required. We check the Born term analytically
and include independent on-shell counterterms, differentiating both
transfer denominators in the identical case. The finite interference
requires no real-emission subtraction. These references use angular
quadrature, with separate generated SPINAS integrations by CalcHEP
and MadEvent.

```bash
tool=$PWD/tests/SM-1-loop-inventory/finite-crossed
out=$PWD/tests/results/neutrino-elastic
for i in {0..17}; do
    mkdir -p "$out/neuscat-1/$i" "$out/neumg-1/$i"
    (cd "$out/neuscat-1/$i" && python3 -B "$tool/fournu.py" run "$i" \
        --build "$BUILD" --spinas "$SP" --madgraph "$MG" --calchep "$CH" && touch passed)
    (cd "$out/neumg-1/$i" && python3 -B "$tool/fournu.py" direct "$i" \
        --madgraph "$MG" --ufo "$UFO" && touch passed)
done
python3 -B "$tool/fournu.py" audit "$out" --require-complete
```

## Neutral point checks while the surveys run

If a direct MadLoop grid already exists in `reference-1/AZAZ`, a fresh host
callback can be tested without waiting for either integration. Use the
same `out` directory that holds the independent grid.

```bash
tool=$PWD/tests/SM-1-loop-inventory/finite-crossed
out=$PWD/tests/results/finite-order
mkdir -p "$out/angle-1/AZAZ"
(cd "$out/angle-1/AZAZ" && python3 -B "$tool/neutral.py" host AZAZ \
    --points-only --build "$BUILD" --spinas "$SP" && touch passed)
python3 -B "$tool/match.py" "$out" --points-only
```

The `crossed-points.tsv` report uses the completed host whenever available.
The normal `crossed.tsv` integration report never counts a callback-only
test as a Monte Carlo comparison.

## Inverse point checks while the surveys run

For a loop-induced inverse reaction, the exported SPINAS event callback
can also be built with `run_hosts.py --build-only --physical-order ...`.
In an empty directory, `probe_inverse.py` requests this callback, generates
the physical beam order independently with MadGraph and calls MadLoop
on the same 8 and 16 Gauss-Legendre nodes. The example uses the inverse
of channel 13, two photons to two gluons. It uses the compiled native
model and zero widths. The example requests fixed quadruple precision.
The default `--precision auto` compares reduction orderings with rescue
available. Fixed precision omits the ordering comparison.

```bash
tool=$PWD/tests/SM-1-loop-inventory/finite-crossed
out=$PWD/tests/results/inverse-points
i=13
mkdir -p "$out/point-1/$i"
(cd "$out/point-1/$i" && python3 -B "$tool/probe_inverse.py" "$i" --precision quadruple \
    --build "$BUILD" --spinas "$SP" --madgraph "$MG" --ufo "$UFO" && touch passed)
python3 -B "$tool/probe_inverse.py" --report "$out"
```

The `points.tsv` file retains both squares, both pole coefficients and
the MadLoop return code at every angle. A successful check requires
positive finite squares, relative differences below or equal to
`1e-7`, and each absolute pole below or equal to `1e-7` times the largest
MadLoop square. These are point checks only. No survey result or sampling
uncertainty can be inferred from them.

To diagnose the precision of a massless final-state momentum, repeat
the same command in a separate `nullcheck-1/$i` folder with the same
`--precision` and add `--null-replay`. For the same energy and longitudinal
momentum, the transverse components can be chosen so that their squared
sum agrees with the null-shell value to better than double precision.
The resulting small rotation about the beam axis leaves the unpolarized
observable unchanged. Both providers receive the same momenta, saved in
`kinematics.tsv`. The independent MadLoop source remains unchanged.
Use `--report "$out" --null-replay` to write `inverse-null.tsv`, separate
from the original `inverse-points.tsv`. A precision replay cannot
establish that the original input passed.

A second optional control, `--beam-replay`, also preserves the longitudinal
component when an incident beam momentum is added and then subtracted.
The nominal angle is rounded by at most one unit in the last place of the
longitudinal sum before constructing the two transverse components.
This matters because a small error in the difference of two internal
momenta can reintroduce a nonzero invariant for an external null leg.
Use `beamcheck-1/$i` and `--report "$out" --beam-replay` for this check.
The file `inverse-beam.tsv` records it separately. The replay audit verifies
the actual momentum components, MadLoop precision and model parameters.
Keep the computation at the same precision when testing input rounding.

## Inverse survey checks at higher statistics

The host runs in `inverse.py` and `neutral.py host` accept `--points`
and `--iterations` to control the initial survey size. With
`--precision quadruple` the independent loop-induced survey uses
quadruple precision in MadLoop. The scripts forward these options to
the exported `run_hosts.py` command. They do not adjust the model, cuts
or beam selections to obtain agreement. A native error as large as the
16-point angular integral requires review even when the pulls are small.

Retain an initial outlier and write any higher-statistics survey in a
new folder. The following example uses an inverse process originally
in `$out/inverse-1`, with a different seed in the reference survey.
The audit preserves the original result in `inverse.tsv` and writes
`follow.tsv` separately. A precision replay is not an independent
sampling test if its seed is unchanged. For a different neutral scattering
region, use the physical key, for example `AZAh`, with `host-1/AZAh` and
`regioncheck-1/AZAh` in the same layout. The audit identifies the original
physical beams and requires a new reference seed and a larger call count.

```bash
i=27
python3 -B csource/sm_loop_hosts/native_mg.py "$out/inverse-1/$i/inputs.json" \
    --madgraph "$MG" --ufo "$UFO" --seed "$((8981+i))" --precision quadruple \
    --points 600 --iterations 5 --output "$out/follow-1/$i" && touch "$out/follow-1/$i/passed"
python3 -B tests/SM-1-loop-inventory/finite-crossed/follow.py "$out"
```

## Repeat a fixed-precision review with beam-preserving momenta

Keep a failed automatic grid in `$out/point-1/$i` and the fixed-precision
repeat in `$out/quad/point-2/$i`. If the latter still shows a discrepancy,
a separate `--beam-replay --precision quadruple` run can diagnose rounding
of the momentum components without changing the reduction precision.
Write that run to `$out/quad/beamcheck-3/$i` with the same grid settings
and set its `passed` marker only on success. Regenerate the two independent
audit files with

```bash
probe=tests/SM-1-loop-inventory/finite-crossed/probe_inverse.py
python3 -B "$probe" --report "$out/quad" --original "$out"
python3 -B "$probe" --report "$out/quad" --beam-replay
```

Pass both `--induced-precision-replay "$out/quad/inverse-precision.tsv"`
and `--induced-precision-beam-replay "$out/quad/inverse-beam.tsv"` to
`coverage_report.py` alongside the original `--induced-probes` grid.
The audit checks both steps, retains all three errors and leaves the
integrated rate untouched.

With a single massive incident particle and two massless daughters,
even stored energies adding to 500 GeV in double precision can miss
that sum as exact numbers. If the beam test still requires review, use
`--energy-replay --precision quadruple` as a further diagnostic.
It keeps the massive beam energy and computes the other energy as its
complement. Both three-momentum magnitudes equal the massless beam
energy. The probe verifies all four components of momentum conservation
exactly for the stored doubles. The outgoing shell bound and the original
cuts are unchanged.

Save this separate run under `$out/quad/energycheck-4/$i`. Then run
`python3 -B "$probe" --report "$out/quad" --energy-replay`. The report
`inverse-energy.tsv` compares back to the same fixed-precision grid.
It does not modify the original surveys, beam test or point records.
