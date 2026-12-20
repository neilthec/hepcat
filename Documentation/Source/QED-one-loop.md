# Massive QED at one loop in C++

For exact expressions before setting numerical inputs, see
[one-loop formulas and SPINAS export](One-loop-formulas.md).

Use `hepcat::qed_loop::one_loop` for a renormalized one-loop amplitude
with arbitrary numbers of electron-positron pairs and photons. Use
`hepcat::qed_loop::two_point` for the electron self-energy and the transverse
photon vacuum polarization of **one massive charged species**. The class uses
two-component angle and square spinors in physical 3+1 dimensions. It accepts a
real invariant and returns complex coefficients, including the upper boundary
values above the production thresholds.

## Run the comparison

From the HEPCAT root, using the [native build prerequisites](../../csource/README.md),

```sh
cmake -S csource -B tests/results/loop-build -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=ON
cmake --build tests/results/loop-build -j2 --target hepcat-qed-loop test_qed_loop \
  test_qed_loop_plan test_qed_loop_charged test_qed_loop_light test_qed_loop_higher
tests/results/loop-build/hepcat-qed-loop models
ctest --test-dir tests/results/loop-build -R '^qed_loop' --output-on-failure
```

The [example](../../tests/QED-1-loop.cpp) sets the overall loop factor
`e²/(16π²)` to one in the two-point comparison. Its general examples use `e = 1`. Use the actual charge for a
physical calculation. The two input models are the constructive QED vertices
and the four-point part of the QED amplitude table. No higher-point tree or
external reference model is needed.

## Evaluate a scattering amplitude

Include [qed_loop_amplitude.hpp](../../csource/qed_loop_amplitude.hpp) and link
to the CMake target `hepcat_qed_loop`. This complete example computes the
one-loop Compton contribution, with both electrons spin up. It uses the same
test parameters as the four-point checks, in units of the electron mass.

```cpp
#include "qed_loop_amplitude.hpp"
#include <cmath>
#include <iostream>

int main() {
    using namespace hepcat::qed_loop;
    const hepcat::model v("models", 3, "QED", 3);
    const hepcat::model t("models", 4, "QED", 4);
    const one_loop loop(v, t, {1, 1, 0.5L, 8, 1});
    const real c = 1 / std::sqrt(2.L);
    const value I(0, 1);
    const auto amp = loop.prepare({
        electron_state({1,0,0,0}, 1, 0),
        electron_state({1.05L,-.2L,0,.25L}, 1, 0, true),
        {leg::photon, {.25L,0,0,.25L}, {0,c,I*c,0}},
        {leg::photon, {-.2L,-.2L,0,0}, {0,0,-I*c,-c}}
    });
    auto result = amp.refine(16, 22, 1.e-9L, 1.e-9L);
    if (!result.converged) return 1;
    std::cout << amp.cycles() << " cycles, amplitude "
              << result.amplitude << '\n';
}
```

There are eight cycles. Multiplying the result by `16*pi*pi` gives
approximately `0.2085045451`. The amplitude includes the charge powers
and loop normalization. It is a complex virtual correction with the
external legs amputated. To obtain a cross-section correction one also
needs interference with the tree, spin sums or averages, and infrared
cancellation with the corresponding real radiation. The [fixed-order driver](#four-point-rates-at-fixed-order) performs these steps for two-body QED processes.

### Specify external states

All momenta enter in the order energy, x, y, z. The metric is (+,-,-,-).
Give `electron_state` the physical momentum, mass, spin index 0 or 1
and optionally `true` for an outgoing electron. The helper constructs
the two rest-chart spinors and handles crossing. For a photon use
`helicity_photon(angle, square, helicity, reference)`. The reference is
an angle spinor for +1 or a square spinor for -1. Angle brackets use
the determinant and square brackets its negative. For an outgoing
photon cross the momentum, helicity and spinors consistently.

One can also set `external` directly. The fields are the particle type,
incoming momentum, photon polarization, and the pair of angle and
square spinors. Supply a column for `leg::electron` or a dual row for
`leg::positron`. In particular an outgoing physical electron uses the
latter type and negative incoming momentum. The dual row is contracted
as supplied, without a second complex conjugation. Choose a component
by setting one entry to one and all others to zero. This is useful for
a proper function with an off-shell probe. The fermion sign refers to
matching the ordered sources with the ordered sinks.

### What is automatic

* The [cycle planner](../../csource/qed_loop_plan.hpp) partitions the
  labeled external legs into rooted trees. Charge fixes the allowable
  joins. It removes rotations, duplicate traversals, external self-energies
  and closed charged loops with an odd number of photon attachments.
* The code sums the rooted trees by subsets with the fermionic exchange
  signs. It performs the internal spin sums before continuing a mass or
  momentum link away from its pole. It expands the numerator only in the
  four loop momentum components. Repeated contracted derivatives supply
  all the angular moments.
* The electron and photon two-point subtractions, the vertex counterterm
  fixed by the electron field residue, and the gauge-invariant sum of
  four-photon orders exhaust the UV cases. The last uses subtraction
  at zero external momenta with fixed photon probes. This retains the
  finite local contribution. The remaining cycles use convergent integrals.
* The returned proper or scattering functions use on-shell subtraction.
  Spin algebra stays four-dimensional, and the divergent terms use
  dimensional reduction with its finite terms. The virtual photons on
  the cycle have positive infrared mass. Hard tree exchanges remain
  massless. Singular hard exchanges require a separate pole limit.

### Choose the integration method

* `loop.evaluate(legs, order, deformation)` integrates a cycle at a time
  and caches common branches. `loop.visit(legs, callback)` exposes each
  cycle and its individual prepared integral. Sum all contributions before
  interpreting cancellations. Individual terms need not be gauge invariant.
* `loop.prepare(legs)` retains every numerator polynomial. Use
  `amp.evaluate(order, deformation)` for fixed tensor-product Gauss
  quadrature, or `amp.refine(first, last, abs_tol, rel_tol, deformation)`
  to compare successive orders. The latter stops at the first acceptable
  change or returns `converged=false` at the last order. The tolerances
  apply to the full amplitude. Order agreement is a diagnostic, not an
  error bound. If there is a unique very light link, Gauss quadrature
  concentrates nodes near its corner of the simplex.
* `amp.sample(cube, deformation)` supplies the summed integrand with
  the Jacobians included for use with a separate integration routine.
  Use `amp.dimension()` open-unit-interval coordinates. Assign each
  parameter a fraction of the remaining weight and the last parameter
  the remainder. Shorter cycles ignore unused variables. Two-point
  insertions are integrated analytically or by the two-point quadrature
  and are constant in this cube. `loop.sample(legs, cube, deformation)`
  also works without retaining all polynomials.
* The default displacement is zero. For real invariants above a physical
  cut use a positive contour displacement and check both it and the order.
  The [four-electron test](../../csource/qed_loop_charged_tests.cpp) at
  `s/m² = 7` uses orders 52 and 64 with displacements 3.5 and 3.8.
  A displacement multiplies the simplex gradient divided by the largest
  squared mass or absolute pair invariant on that cycle. It selects
  the negative imaginary part of the denominator.

The algorithm has no list of allowed external processes. The bit mask
supports up to 64 labels. Factorial growth and the number of quadrature
variables limit feasible runs much earlier. The code assumes one massive
charged species, a minimal local current and a covariant photon contraction.
It handles real pair invariants and analytic tests with complex momenta.
Bubble invariants must be real. Complex pair invariants in higher integrals
require a positive real denominator on the integration region. Pinches,
singular forward limits and arbitrary complex sheets can require additional
analysis. An unconverged integral cannot be counted as a validation.

The standard tests include independent cycle counts through six legs, signed
amplitudes through four, Ward and exchange checks at five, and a six-photon
integrand comparison. To also run the slower integrated six-photon example,
use `tests/results/loop-build/test_qed_loop_light models --integrate`.

## Evaluate a two-point function

Include [qed_loop.hpp](../../csource/qed_loop.hpp) and link your target to
`hepcat_qed_loop`. This example uses the electron mass as its unit.

```cpp
#include "qed_loop.hpp"
#include <cmath>
#include <iostream>

int main() {
    using namespace hepcat::qed_loop;
    const hepcat::model vertices("models", 3, "QED", 3);
    const hepcat::model trees("models", 4, "QED", 4);
    const real m = 1, alpha = 1.L / 137;
    const real e = std::sqrt(4 * std::acos(-1.L) * alpha);
    const two_point loop(vertices, trees, {m, e, m/100, 100*m, m});
    const real s = 5 * m * m;
    const auto a = loop.evaluate(s, method::sewing);
    const auto b = loop.evaluate(s, method::dispersion);
    const auto c = loop.evaluate(s, method::sewing, spin_scheme::conventional);
    std::cout << a.dimensional.on_shell.Pi << '\n'
              << b.dimensional.on_shell.Pi << '\n'
              << c.dimensional.on_shell.Pi << '\n';
}
```

The inputs in order are the positive electron mass, real nonzero charge,
positive photon infrared mass, heavy Pauli-Villars mass and positive
dimensional regularization scale. Use one system of units and a heavy mass
larger than either light mass. Keep the photon mass positive through the
pole derivative. The electron field normalization has a soft logarithm.
The invariant `s` is the signed momentum squared, in mass units squared.

### What the two-point methods compute

* `method::sewing` closes the four bracket products on the `s13` pole
  of `e,E,E,e` in model 4. The two marked ends are 3 and 4. An
  equal-end mass link closes by taking twice its two-component trace.
  Unlike ends close by taking minus twice the adjugate. The photon
  two-point function uses the two cubic helicities of model 3 and a null
  spinor probe. Only the resulting scalar moments are integrated.
* `method::dispersion` independently uses the other pairing, with the
  identical-particle sign and crossed labels included. It computes two-body
  spin sums and integrates the subtracted discontinuities. The leading
  spectral density fixes the UV pole. `loop.cut(s)` returns the imaginary
  parts divided by π before heavy subtractions.
* Both routes use the open tree pairing unchanged off shell. No extra
  longitudinal product is added. This is a choice for an unconserved
  current. It agrees with the conventional Feynman-gauge continuation
  in the comparison. On-shell helicities alone do not select it.
  Both pairings and both helicity couplings must agree. The reader
  rejects unsupported spinor products, even some equivalent rewrites.

### Read the two-point result

Each `coefficients` contains `A`, `B` and `Pi`, including the coupling factor.
The electron insertion has momentum coefficient `A` and mass coefficient
`B`. The photon correction relative to tree-level exchange is `-Pi`.
The on-shell subtraction fixes the pole mass, unit electron residue and
`Pi_R(0) = 0`. The subtracted functions are evaluated at the requested
invariant, which may be off shell.

* `dimensional.pole` multiplies `1/ε - EulerGamma + log(4π)`. Add
  `dimensional.finite` for the bare coefficient through order ε⁰.
  `dimensional.on_shell` holds the renormalized values. The corresponding
  mass shifts and field counterterms have `_pole` and `_finite` suffixes.
  The conventions are `m0 = m - mass_shift` and `Zi = 1 + deltai`.
* Both spin choices continue the loop measure to `D = 4 - 2ε`. The default
  `spin_scheme::dimensional_reduction` keeps the spin count at four.
  `spin_scheme::conventional` applies the finite one-loop conversion to
  conventional dimensional regularization. At fixed positive infrared
  mass the changes in `(A, B, Pi)` are `(1, -2, 0) e²/(16π²)` before
  subtraction. The corresponding counterterms remove the changes.
* `regulated` and `pv_subtracted` use finite Pauli-Villars masses, before
  and after subtraction. The unsuffixed `mass_shift`, `delta2` and `delta3`
  also use these masses. The top-level `on_shell` takes the heavy-mass
  limit analytically. Compare `pv_subtracted` at increasing masses to test
  that limit.

The two-point comparison uses `long double`, whose
precision depends on the platform. Extremely small mass ratios can make
a threshold numerically indistinguishable from the pole. Invalid inputs,
unresolved quadrature and unsupported structures raise exceptions. The
[regressions](../../csource/qed_loop_tests.cpp) include analytic special
values, independent scalar integration benchmarks, both sides of thresholds,
changes of units, scale dependence and a deliberately altered model row.

## Four-point rates at fixed order

The optional `hepcat_qed_nlo` target supplies the same signed integrands to
MadEvent and to CalcHEP's `n_calchep`. It implements one massive species of
minimal QED with on-shell mass and charge and both dimensional scales set to
the mass. The physical order is two incoming particles followed by the
outgoing particles. At four points use these representatives, up to charge
conjugation and relabeling.

| Labels | Initial and final states | Order of the reported rate |
| --- | --- | --- |
| `aaeE` | γγ → e⁻e⁺ | NLO including γ radiation |
| `eEaa` | e⁻e⁺ → γγ | NLO including γ radiation |
| `eaea` | e⁻γ → e⁻γ | NLO including γ radiation |
| `eeee` | e⁻e⁻ → e⁻e⁻ | NLO including γ radiation |
| `eEeE` | e⁻e⁺ → e⁻e⁺ | NLO including γ radiation |
| `aaaa` | γγ → γγ | Leading loop-induced square |

Four photons have zero tree amplitude. Relative NLO for that reaction
requires a two-loop amplitude. The extra-photon tree also vanishes. These
are fixed-order inclusive photon-radiation calculations. They do not include
other final states such as additional charged pairs, beam distributions,
showers, event unweighting or detector simulation.

### Build and run

The default CMake build needs no new dependencies. To opt in, provide a
Fortran compiler and a compatible build of COLLIER, including its Fortran
module. The runs used COLLIER 1.2.9, MG5_aMC 3.8.1 and CalcHEP 3.9.2 on
macOS. Set `COLLIER_ROOT`, `MG5` and `CALCHEP` to their respective directories.
Use the following commands from the repository root with new output paths.

```sh
build="$PWD/tests/results/nlo-build"
cmake -S csource -B "$build" -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=ON \
  -DHEPCAT_QED_NLO=ON -DCOLLIER_ROOT="$COLLIER_ROOT"
cmake --build "$build" -j2 --target test_qed_nlo test_qed_nlo_matrix
ctest --test-dir "$build" -R '^qed_nlo' --output-on-failure
lib="$build/libhepcat_qed_nlo.dylib"
python3 csource/qed_nlo/madevent/run.py --madgraph "$MG5" --library "$lib" \
  --output tests/results/me-rates --points 24000
python3 csource/qed_nlo/calchep/run.py --calchep "$CALCHEP" --library "$lib" \
  --output tests/results/ch-rates --high-statistics
```

Adjust the shared-library extension on other systems. Use simple paths
without spaces. Add `--process eaea` to run only Compton scattering.
Both drivers take `--mass` and `--roots` in GeV, `--inverse-alpha`,
`--angle-cut` for the elastic charged reactions and `--profile` for the
soft subtraction. Use `--help` for the full list. MadEvent generates a
private, single-channel phase-space host with labeled scalar slots. The
exporter replaces the dummy matrix element, keeps the adaptive grid based
on the absolute weight and reads the signed survey integral. The
[CalcHEP driver](../../csource/qed_nlo/calchep/README.md) prepares numerical
sessions with signed weights enabled only for this interface. The supplied
generator installations stay unchanged.

For the benchmark, the lepton mass is 1 GeV, a convenient unit for this
check. The inverse fine structure constant is 137.035999084. The energy
is 2.5 GeV for charged reactions and 1 GeV for four photons. For Møller
and Bhabha scattering require both outgoing charged particles to have
|cos θ| below 0.8 in the initial center of mass, including radiation.
Smaller masses or higher energies can produce sharply peaked integrands.
The implementation rejects a failed pole or angular interpolation check.
Convergence tests at the benchmark energy do not guarantee accuracy at
arbitrary boosts or near thresholds.

The two results files are `rates.csv` and `results.tsv`. The totals are in
pb. Add the two-body weight (Born, virtual interference and integrated
soft subtraction) and the real weight (radiation minus local subtraction)
after separate phase-space integrations. The separate Born diagnostic in
CalcHEP is already included in the first contribution. When comparing a
new calculation, repeat with a different profile and independent seed.
For example `--profile 0.3 --seed 20261218` moves weight between the two
integrals while preserving their sum.

### Use the C++ interface

```cpp
#include "qed_nlo.hpp"
using namespace hepcat::qed_nlo;
settings s{"eEeE"};
s.max_abs_cos = 0.8;
integrand w("models", s);
event p{{{1.25,0,0,0.75}, {1.25,0,0,-0.75},
         {1.25,0.72,0,0.21}, {1.25,-0.72,0,-0.21}}};
double full = w(term::two_body, p);
double direct = w.direct_two_body(term::two_body, p);
auto accuracy = w.checks();
```

Build the integrand once per channel. Momenta are positive-energy
(E,px,py,pz) in the beam center of mass, with leg one on +z. The class
includes the initial spin average and final symmetry factor. Supply flux,
phase space and unit conversion once in the integrator. `term::born` gives
the tree square, `term::virtual_subtracted` gives the finite two-body
remainder, and `term::two_body` gives their sum. In the four-photon case
the entire two-body result is the finite loop square.

Use `term::real_subtracted` with an additional photon after the Born legs.
Integrate the full labeled phase space. HEPCAT selects the sector where
this photon is the least energetic final photon for the exact tree.
The extra multiplicity cancels the additional factorial. The subtraction
has its own support, including negative weights. The projection preserves
the direction of leg three in the recoiling pair's rest frame. A linear
profile with support up to `profile * Emax` multiplies the soft square
and the inverse two-body phase-space ratio. The code integrates this
term analytically over photon energy and polar angle and numerically over
one smooth parameter. The integrated pole must cancel the virtual pole.
The two-body interpolation is checked on additional angles. The local
counterterm always uses a directly evaluated Born square.

For individual momenta, `matrix::evaluate` returns Born, finite interference
and single pole, or the leading loop square in the finite field for four or six
photons. `matrix::real` returns the exact emitted-photon tree square.
These lower-level calls take momenta **in units of the lepton mass** and
include only the initial average and final spin sum. COLLIER has global
state. Use separate processes for independent integration workers.

### Check with independent amplitudes

The two integrations above share their physics provider. For an independent
prediction, run the [massive-beam MG5_aMC tests](../../tests/checks/qed-nlo-native/README.md)
and the [standalone MadLoop and light-by-light tests](../../tests/checks/qed-nlo-madloop/README.md).
The former modify a private copy for fixed massive beams. The latter
need no MadFKS changes. The [separate slicing check](../../tests/checks/qed-nlo-hard/README.md)
uses only standalone MadGraph trees and MadLoop virtual terms. All
comparisons require aligned masses, couplings, cuts, energies and spin
averages. To compare the full benchmark using the same settings, pass
the four generated files in order.

```sh
python3 tests/checks/qed-nlo-compare.py tests/results/me-rates/rates.csv \
  tests/results/ch-rates/results.tsv tests/results/qed-nlo-native/cross_sections.csv \
  "$scratch/light.dat"
```

The last three columns give signed differences divided by the quadrature
sum of the reported Monte Carlo errors. Missing channels, missing samples,
and nonfinite estimates are errors. A discrepancy larger than five
combined errors exits with failure for investigation.

### Five-, six- and seven-point rates

The Born process has three, four or five outgoing particles. The labels
are in physical order with the two beams first. See the
[full list and host controls](../../csource/qed_nlo/madevent/README.md).
For example, to integrate double Compton scattering with all three
terms in one call to each host, start with small samples.

```sh
python3 csource/qed_nlo/madevent/run.py --madgraph "$MG5" --library "$lib" \
  --process eaeaa --terms 4 5 2 --points 32 --iterations 3 \
  --output tests/results/me-three
python3 csource/qed_nlo/calchep/run.py --calchep "$CALCHEP" --library "$lib" \
  --process eaeaa --terms 4 5 2 --calls '1x1 64x4' \
  --output tests/results/ch-three
```

Use larger, independent samples for production. Term 4 is the Born
square plus integrated subtraction, term 5 is the finite interference
and term 2 includes real emission with the subtraction removed. Add these
three signed estimates in pb and combine their errors in quadrature.
The loop usually costs much more per call. Separate the terms with
`--terms` and use a different budget for each. Terms 4 and 5 correspond
to `term::born_integrated` and `term::finite_virtual`. The original value
`term::two_body` remains available for the sum on Born phase space.
The C interface expects one four-momentum per Born leg plus the
extra photon for term 2. The public C++ event has eight slots, so
recompile the client as well as the library.

For N outgoing particles of total mass M (sum of rest masses), the
benchmark uses W = max(2.5 m, M + 0.5 m) in the incoming center of mass.
With two or more charged pairs including the beams, require
|cos θ| < 0.8 for each outgoing charge. If the Born final state has k
photons, require at least k photons of energy above 0.1 (W − M) in
both the Born and real samples. An extra photon is allowed at any energy.
This is a resolved-photon observable. It overlaps other multiplicities,
so do not add the different reactions together.

For subtraction, boost the recoil against the tagged photon to rest.
Rescale all remaining spatial momenta by the same positive factor
until the on-shell energies sum to W. HEPCAT includes the radial
phase-space Jacobian, checks the virtual pole at the actual Born
point and evaluates the real and projected cuts separately. No
one-angle interpolation is used for multiparticle kinematics.
The low-energy six-photon result at W = m uses simplex quadrature
for the tensor moments. It is a leading loop square. Five and seven photons
give zero by charge conjugation. Neither is a relative NLO calculation.

Once you have pilot measurements, use the sample allocator separately on
each host. For example,

```sh
python3 tests/checks/qed-nlo-schedule.py --percent 0.3 tests/results/me-three/terms.tsv
```

Use the column for the host that produced the pilot. For each term
launch a new integration with an independent seed and the indicated
`--calls` schedule in CalcHEP or `--points` and `--iterations 3` in
MadEvent. The allocation estimates variance per unit of computing cost,
subject to minimum samples. It does not guarantee a given error. Repeat
with larger samples if a grid is poorly trained or the error is too large.

For an independent check use the
[fixed-beam MadFKS adapter](../../tests/checks/qed-nlo-native/README.md).
Collect the corresponding timing rows with its `analysis.py` and compare
the charged reactions with the same cuts and independent seeds.

```sh
python3 tests/checks/qed-nlo-higher.py --process eaeaa \
  --calchep tests/results/ch-three/terms.tsv \
  --madevent tests/results/me-three/terms.tsv \
  --madgraph madfks.tsv --percent 1
```

The program reports the integration CPU seconds and estimates the time for
a common relative statistical error by inverse-square scaling. The latter
is a Monte Carlo efficiency estimate. Compilation, event generation,
numerical rescue rates and grid training can affect extrapolations.
A [separate check](../../tests/checks/qed-nlo-multi-mg/README.md) inserts
standalone MadGraph matrices into the same subtraction as HEPCAT. This
tests matrix elements while the MadFKS run also tests the subtraction.

### Seven-point comparison with MadLoop and MadFKS

For a charged reaction the comparison can be run with one command.
For example, the following computes an electron and a positron going to
five resolved photons, inclusive of an extra photon at NLO.

```sh
python3 tests/checks/qed-nlo-crosscheck.py eEaaaaa \
  --madgraph "$MG5" --calchep "$CALCHEP" --library "$lib" \
  --collier "$MG_COLLIER" --ninja "$MG_NINJA/lib" \
  --output tests/results/compare-five-photons
```

Use a new output directory. This is a production calculation, which can
take hours. The two HEPCAT hosts use the same physics defaults described
above. The third calculation uses MG5_aMC's own tree, MadLoop virtual
and MadFKS subtraction with the [fixed-beam adapter](../../tests/checks/qed-nlo-native/README.md).
It does not use HEPCAT weights. The example assumes a standard double-precision
static COLLIER directory for MadLoop and a Ninja prefix with OneLOop.
These options select the two reduction libraries and leave CutTools
available for rescue. Omit the two options for a CutTools-only installation.
Seven-point runs evaluate all loop helicities and request the more
stringent MadLoop pole check with precision rescue. The HEPCAT MadEvent
survey uses the massless phase-space map when all five daughters are photons.
The cuts, charges, energy, flux and identical-particle factors are matched
automatically. For example, at 2.5 GeV the five-photon sample requires at
least five photons of energy 0.25 GeV or more. A sixth resolved photon is
allowed. There is no need to generate a validation point or pass HEPCAT
weights to the reference program.

The adapter works on a separate copy of MG5_aMC. The two host files
`terms.tsv`, the independent `madfks.tsv` and `comparison.tsv` retain the
individual estimates, their errors and the integration CPU times.
The CPU estimate at a common precision assumes inverse-square-root
scaling. The default target is 0.3 percent at five points and 1 percent at
six and seven. The option `--percent` changes only this projection.
Repeat with `--seed 78331` and a fresh output path to generate new samples
for all three calculations. To change the MadFKS integration budget, use
`--sample SEED GRID GRID_ITERS POINTS ITERS` once per independent grid.
An explicit sample overrides the native seed as well. At seven points
use the same budget for each grid. The comparison averages the signed
MadFKS totals equally and takes the larger of the propagated statistical
error and the standard error from the scatter between grids. Use the separate
drivers for higher statistics in individual HEPCAT contributions.
The ordinary tree-level SPINAS exports still compute tree-level rates.

The seven-point reactions use all 128 spin choices. To inspect the
interference at an individual point, call `matrix::helicities(legs,p)`.
The returned weights have **no** initial average, flux or identical-particle
factor. Read helicities in physical order, with minus before plus and
the first beam as the most significant bit. Thus index 1 has only the
last leg positive. Summing each field and dividing by four reproduces
`matrix::evaluate`. The fixed-helicity comparison tests the Born square,
the finite interference and its single infrared pole. It cannot determine
the entire complex virtual amplitude. The seven-photon amplitude vanishes
by charge conjugation and has no Born-level NLO rate.

#### Repeating a sensitive virtual point

For seven legs, large cancellations can spoil double-precision tensor
reduction. If the virtual pole disagrees with the integrated soft term,
HEPCAT retries the second COLLIER reduction with two choices of loop
momentum. Both poles and the two finite terms have to agree within
the numerical tolerance. If this check fails the integration stops. Do not
drop that event or change the seed. Rebuild the HEPCAT provider with
higher precision and rerun the same term. For a production run it is
also possible to use this build from the outset. The following uses
GNU Fortran 12 on Linux with binary128 support and the copy of
COLLIER 1.2.9 supplied with MG5_aMC 3.8.1.

```sh
work="$PWD/tests/results/quad-tensors"
bash csource/qed_nlo/build-collier-quad.sh "$MG5" "$work"
cmake -S csource -B "$work/hepcat" -DCMAKE_BUILD_TYPE=Release \
  -DHEPCAT_QED_NLO=ON -DHEPCAT_COLLIER_QUAD=ON \
  -DCOLLIER_ROOT="$work/COLLIER-1.2.9"
cmake --build "$work/hepcat" --target test_qed_nlo test_qed_nlo_matrix
ctest --test-dir "$work/hepcat" -R '^qed_nlo' --output-on-failure
lib="$work/hepcat/libhepcat_qed_nlo.so"
```

Use a fresh host cache with this library. This promotes the internal
tensor reduction. External momenta, returned tensors and the host
interfaces remain double precision. Keep the promoted COLLIER build
separate from MadLoop's own libraries. The individual-helicity and
spin-summed [standalone comparisons](../../tests/checks/qed-nlo-multi-mg/README.md)
can run independently of the cross-section integration.
