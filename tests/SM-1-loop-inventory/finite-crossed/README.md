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
TSV files, `inputs.json`, `passed` and `native/` comparison tables for
the audit. The generated project and MG build directories are disposable.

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
