# Loop-induced Standard Model amplitudes in native HEPCAT

Use the [model 1 catalog](SM-one-loop-catalog.md) to locate any of the
388 two-, three- and four-point families and its validation record.

For exact expressions before setting numerical inputs, see
[one-loop formulas and SPINAS export](One-loop-formulas.md).

For symbolic open fermion lines, infrared subtraction and finite gluon
amplitudes see [open currents and gluons](SM-open-line.md). Run
`hepcat-sm-loop models qcd` for inclusive widths and a color-summed
four-gluon example.

For the [electroweak vertex and field corrections](SM-ew-current.md)
to leptonic and quark decays run `hepcat-sm-loop models currents`.
For [massive electroweak currents](SM-massive-current.md), including
top decay and the bottom Yukawa coupling, run `hepcat-sm-loop models massive`.
For [radiation from two massive pairs](SM-pair-photon.md) run
`hepcat-sm-loop models pairs`. With `HEPCAT_SM_PAIR` enabled this includes the
[virtual photon and inclusive rate](SM-pair-virtual.md). Use `pairs --spinas DIR` for its
[SPINAS project](SM-pair-spinas.md). Use `pairs --closed` to include the
[closed-fermion contribution](SM-pair-closed.md) in the comparison. Use
`pairs --weak-products` for all cancellations or `pairs --weak-boxes` for
the part with four denominators when inspecting [massive weak exchanges](SM-pair-weak-box.md)
between the two fermion lines at a fixed angle.
Use `pairs --weak-vertices` for the [weak vertex on either line](SM-pair-weak-vertex.md)
with two internal fermions and one massive boson. Use `pairs --boson-vertices`
for [the other vertices](SM-pair-boson-vertex.md) with two massive bosons
and one fermion. The separate
[virtual example with massless beams](SM-massive-pair.md) uses
`pairs --benchmark` and requires COLLIER.
For [electroweak four-fermion scattering](SM-four-fermion.md) and inclusive
neutrino rates, run `hepcat-sm-loop models four`.
The [three-jet calculation](SM-three-jet.md) gives a finite virtual
interference for a transverse current. Use [massless initial-state
subtraction](SM-initial.md) when crossing colored legs to the beams.

The Higgs example evaluates the leading one-loop amplitudes for two photons,
two gluons and a Z with a photon. With no channel it shows the top and W
contributions to the two-photon amplitude separately.
It uses the elementary constructive model (model 1) and the two-component
spinor products. The starting point is the [tree sewing prescription](Cubic-sewing.md).
The charged fermion links are shared with the [QED loop calculation](QED-one-loop.md).
No complete amplitude table, reference model or external loop package is needed.

For the two-point functions, pole subtractions and coupling shifts, see
[Electroweak renormalization](SM-ew.md). The native example accepts
`ew` after the models directory to print the counterterms.

## Generate loop configurations

For any ordered set of incoming physical particles, HEPCAT can generate
the connected one-loop products of the constructive model. To try it, build
the example from the repository root.

```sh
b=tests/results/higgs
cmake -S csource -B "$b" -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=ON
cmake --build "$b" -j2 --target hepcat-sm-loop test_loop_sewing test_loop_qed_projection
"$b/hepcat-sm-loop" models cycles --list e E
"$b/hepcat-sm-loop" models cycles --list W+ W-
"$b/hepcat-sm-loop" models cycles --list h A.+ A.+
"$b/hepcat-sm-loop" models cycles u U d D G.+ A.-
ctest --test-dir "$b" -R '^loop_(sewing.*|qed_projection)$' --output-on-failure
```

The first command with `cycles` finds four contributions to the electron
two-point amplitude. The electron can be paired with a photon, a Z or a
Higgs. With a W the internal fermion must instead be an electron neutrino.
For W+ W- the result contains six fermion doublets, the three pairs
W and photon, W and Z, W and Higgs, and four one-link products. Closing
the photon, Z or Higgs on itself gives a factor of 1/2. Closing opposite
W charges gives a factor of 1.
The Higgs example finds two triangles per charged fermion, both orientations
of the W triangle and a two-link W loop with both photons on the same local
product. The last example counts 15,464 products, so we omit `--list`.

Each printed row begins with its signed symmetry factor. Square brackets
enclose the trees attached at one position on the loop. The name between
brackets is the species entering the next position. Parentheses identify
external labels starting at 1. An internal A or G carries the open spin
indices. Only the external particles have assigned helicities.
The two right-hand columns of counts are subsets of the total.

By default the generator omits a one-point insertion on a tree and, above
two points, a two-point insertion on an external leg. Use `--one-point` and
`--external` respectively to include them. An actual one- or two-point
function is kept. With `--proper` each attached tree is a single external
leg. A local four-point product still admits **two** such legs at one corner.

### Using the C++ generator

Include [loop_sewing.hpp](../../csource/loop_sewing.hpp) and link
`hepcat_loop_sewing`. A single planner can be reused for many processes.

```cpp
hepcat::model sm("models", 1, "SM", 4);
hepcat::loop_sewing::planner generate(sm);
generate.for_each_configuration({"e","E","A.+"}, [](const auto& term) {
    const auto& c = term.loop;
    std::cout << term.sign() << "/" << c.symmetry_divisor;
    for (const auto& corner : c.corners) std::cout << " " << corner.next;
    std::cout << '\n';
    return true;
});
```

The planner accepts either an elementary model or the result of
`make_sewing_model`. To include a complete tree catalog use
`make_sewing_model(sm, catalog)`. The elementary SM input alone is
sufficient. Feynman models are rejected. The current implementation uses
cubic and quartic products, oriented fermion bilinears and up to 64 labelled
external legs. The number of configurations can grow factorially.

* Use `for_each_cycle` to keep sums over attached trees factored. A current
  is shared by its set of labels and its open species. A pair of external
  fermions can supply several different species. Each term of the current
  links to its child currents and to the original constructive rows or
  local products in `generate.blocks()`.
* Use `for_each_configuration` to choose one term on each branch. Evaluate
  `branches` in reverse order. Order the lines by external fermion label. The
  parity of the resulting list of antifermion labels gives `exchange_sign`.
  The method `sign()` includes
  one further minus sign for a closed fermion loop. Divide by
  `loop.symmetry_divisor` once. A kernel that already sums these products
  must account for each sign, orientation and symmetry just once.
* The first corner contains external label 0 in C++. Bit i of `leaves`
  corresponds to input i. If the initial momentum is ℓ, the link leaving
  each corner carries ℓ plus the incoming momenta selected by its `shift`
  mask. The final mask is zero. For an internal polarization pair the code
  uses the particle table's first name as the species key, even when that
  name ends in .+. External leaves retain their requested helicity.
  Match a branch to a port with `generate.internal_field(name)`. For the
  other end of a link use `generate.conjugate(name)`. These functions
  identify polarization partners without confusing opposite W charges.
* The callbacks borrow the data during the call. Return true to continue
  or false to stop. The traversal returns false on early exit.

These are configurations **before** spin and color contraction, charge
conjugation cancellations and loop integration. An allowed configuration
can contribute zero. In particular a closed loop with an odd number of
corners cannot in general be dropped in the SM. The Higgs decay and
electroweak two-point calculations use the generated products with their
respective integration routines. The inventory alone does not give a
renormalized amplitude for an arbitrary process.

An [independent test](../../tests/checks/loop-inventory/README.md) opens
a marked tree and counts its closures. The test compares the multiplicities
by loop length, the symmetry factors and the number of closed fermion loops.
A [second test](../../tests/checks/loop-qed-projection.cpp) compares the
cycles and signed multiplicities with the QED generator through six points,
after applying charge conjugation for a purely electromagnetic fermion loop.

## Running the example

From the repository root with the [native build prerequisites](../../csource/README.md)
installed, run

```sh
b=tests/results/higgs
cmake -S csource -B "$b" -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=ON
cmake --build "$b" -j2 --target hepcat-sm-loop test_higgs_two_photons test_higgs_decays test_higgs_zgamma_fermion test_higgs_feynman
"$b/hepcat-sm-loop" models
ctest --test-dir "$b" -R '^higgs_' --output-on-failure
```

The [example program](../../tests/SM-1-loop.cpp) uses stable particles with
masses of 125, 172.5 and 80.385 GeV for the Higgs, top and W from model 1. To use the routines
in a C++ program, include `model.hpp`, `higgs_top.hpp` `higgs_vector.hpp` and `sm_ew.hpp`
and link the CMake target `hepcat_sm_loop`.

```cpp
hepcat::model sm("models", 1, "SM");
const auto p = hepcat::sm_loop::model_ew_inputs(sm);
const auto top = hepcat::sm_loop::higgs_top(sm, p.mh, p.masses[0], 64);
const auto w = hepcat::sm_loop::higgs_vector(sm, p.mh, p.mw, 64);
const auto sum = top.weighted + w.weighted;
```

Both calls take the elementary model, Higgs mass, internal mass and
Gauss-Legendre order (default 48). Supply real positive masses in common
units. Increase the order to check convergence, especially near a threshold.
The routines support the minimal spinor structures and the ordered SM
species in model 1. The two specialized calls above implement the photon decay. They do not convert
arbitrary HEPCAT tree processes to loop amplitudes.

## Interpreting the result

The conventions are those of [Marciano, Zhang and Willenbrock](https://arxiv.org/abs/1109.5304).
For outgoing photon phases with the same sign of the two equal-helicity
amplitudes, multiply the sum by α [12]²/(4πv) or α ⟨12⟩²/(4πv). Here
v = 2 M_W sin(θ_W)/e. There is no opposite-helicity amplitude.
The width from these two contributions alone is
α² m_h³ |sum|²/(256 π³ v²). The lighter charged fermions are omitted.

| Contribution | Signed form factor at the example point |
| --- | ---: |
| Top, unit charge and color | −1.376524945473 |
| Top with color, electric charge and Yukawa normalization | −1.835366593964 |
| W | 8.324015956811 |
| Sum | 6.488649362846 |

The complex `form_factor` has the model weights stripped. Use `weighted`
to combine contributions coherently. The remaining helicity and Ward
projections have the same normalization as `form_factor`.
`uv_pole` tests the top spin trace. The W reduction requires exact
cancellation of the tadpole and logarithmic pole polynomials, throwing on
failure. `uv_residual` is the coefficient norm after this check.

## The W constant

The tree constructor derives the open two-photon product from the two
minimal W couplings. Keep that product once when joining unresolved
charged-vector emissions. With t = m_h²/(2 M_W²), the integrated trace
multiplies J0 by 16 and Jxy by −8(t + 3). These are the computed
`scalar_coefficient` and `moment_coefficient` fields. J0 and Jxy are
the integrals of 1 and xy over the unit triangle with the same denominator
1 − 2txy − i0. Canceling this denominator gives 2t Jxy = J0 − 1/2.
The coefficient of t in the second polynomial therefore determines
`large_s_limit`. No subtraction constant is supplied. The continuation of
the massive spin sums and the regulated integration are essential inputs.

## Checks

The [test](../../tests/checks/higgs-two-photons.cpp) evaluates signed
complex amplitudes on both sides of threshold, including the threshold
itself. It compares the calculation with the known analytic functions,
with the [unsubtracted dispersive integral](https://arxiv.org/abs/1601.00406),
and above threshold with the angular integral of two tree amplitudes.
The dispersive offsets are zero for the top and two for the W.
The test uses exported data from neither MadGraph nor CalcHEP.

For an additional comparison with CalcHEP 3.9.2 form factors, set CH to
the compiled CalcHEP directory. With GCC or Clang and GMP on the include
and library paths, use the static build above and run

```sh
c++ -std=c++17 -O2 -DHEPCAT_TEST_SLHAPLUS -Icsource \
    tests/checks/higgs-two-photons.cpp "$b/libhepcat_sm_loop.a" \
    "$b/libhepcat_reduce.a" "$CH/lib/libSLHAplus.a" "$CH/lib/ntools.a" \
    -lgmpxx -lgmp -pthread -o "$b/higgs-calchep"
"$b/higgs-calchep" models
```

The test accounts for the common sign convention of HggF and HggV.
It skips this external library at exact threshold because of its special
branch there. This is a comparison with another implementation of the
form factors. The two-tree cut is the independent calculation of the
absorptive part.

## Summing over flavors and computing widths

Run the same executable from the repository root. The columns are the
helicity and color sum in GeV², the width in GeV and, when requested, the
real and imaginary parts of the equal-helicity amplitude in GeV.

```sh
"$b/hepcat-sm-loop" models aa --amplitude
"$b/hepcat-sm-loop" models gg --amplitude
"$b/hepcat-sm-loop" models za --amplitude
```

The gluon amplitude has the common color delta stripped. The two-body
phase space includes the identical-particle factor for aa and gg.
Neither the amplitude nor the squared matrix element includes it.
A Z with a photon has no such factor. Set the internal widths to zero.
The amplitude uses the Z vector coupling extracted from the two chiral
products. The axial part cancels between the two orientations. For W
loops the additional neutral invariant is kept symbolic through the
cancellation of poles. The same integral as in the two-photon case now
has denominator 1 − (mh² xy + mz² y(1−x−y))/m² − i0.

```cpp
#include "sm_radiative_higgs.hpp"
#include <iostream>

hepcat::model sm("models", 1, "SM");
auto p = hepcat::sm_loop::model_higgs_inputs(sm);
auto result = hepcat::sm_loop::higgs_decay(sm, p, "za");
for (const auto& [species, term] : result.terms)
    std::cout << species << ' ' << term << '\n';
std::cout << result.form_factor << ' ' << result.width << '\n';
```

The command line and this example read the elementary model.
Constructing `higgs_inputs{}` explicitly gives the separate fixed input
set in [higgs_decay.hpp](../../csource/higgs_decay.hpp). The electromagnetic and strong couplings and
the vev are independent inputs. Set them consistently with the desired
scheme. The weak angle uses cos θ = mw/mz. Supply the 15 numbers after
the channel in this order to reproduce a given point.

```text
mh mw mz vev alpha alpha_s mt mb mc ms mu md me mmu mtau
```

A zero fermion mass eliminates that Yukawa coupling. Model 1 gives

| Decay | Sum in GeV² | Partial width in GeV |
|---|---:|---:|
| aa | 0.137182892837 | 1.09166677513e-5 |
| gg | 1.72462664149 | 1.37241427491e-4 |
| za | 0.0935834952227 | 6.94978313215e-6 |

These are leading loop-induced rates. They do not include higher-order
corrections or running masses. The [fermion test](../../tests/checks/higgs-zgamma-fermion.cpp)
and [decay tests](../../tests/checks/higgs-decays.cpp) compare against
[Djouadi's functions](https://arxiv.org/abs/hep-ph/0503172). The
[independent Feynman check](../../tests/checks/higgs-feynman.cpp) integrates
the projected W, charged scalar and ghost diagram classes in Feynman gauge
and the reduced fermion integrals on a separate complex contour. See the
[two-photon](https://arxiv.org/abs/2103.10045) and
[Z photon](https://arxiv.org/abs/2103.14248) calculations. The test is a
separate executable. Its code is never linked into the amplitude provider.

## Two-point functions and closed quark cycles

The [fermion vacuum polarization](SM-vacuum.md) returns the UV pole, finite
part and a zero-momentum difference for each supported current pair.

For scattering, configure the optional tensor library as in the
[QED instructions](QED-one-loop.md). The same binary128 COLLIER build
can serve both calculations. This library supplies scalar and tensor
integrals only. HEPCAT constructs their spinor numerators.

```sh
cmake -S csource -B "$b" -DHEPCAT_QED_NLO=ON -DCOLLIER_ROOT="$COLLIER_ROOT" \
      -DHEPCAT_COLLIER_QUAD=ON -DBUILD_TESTING=ON -DCMAKE_BUILD_TYPE=Release
cmake --build "$b" -j2 --target hepcat_sm_scattering test_sm_loop_scattering
ctest --test-dir "$b" -R '^sm_loop_scattering$' --output-on-failure
```

Set HEPCAT_COLLIER_QUAD to OFF when using standard double COLLIER.
The [scattering interface](../../csource/sm_scattering.hpp) takes physical
momenta in the order E, px, py, pz, with two incoming particles first.
For example, with the elementary model in the variable sm,

```cpp
hepcat::sm_loop::vector_scattering v(sm,91.188,80.41900244575616);
hepcat::qed_nlo::event p{{{50,0,0,50},{50,0,0,-50},{50,40,0,30},{50,-40,0,-30}}};
const auto r=v.evaluate("ggaa",p,1/132.507,.118,{173,4.7,3.5,2.5,1.5,1});
std::cout << r.averaged << '\n';
```

This gives 4.31863828494e-5. Use "ggza" with a massive Z in the third
slot for a Z and a photon. A zero internal mass retains the corresponding
massless quark in this calculation. Sum the complex flavor amplitudes
before squaring. Helicity order is lexicographic with minus first and
longitudinal between minus and plus for a Z. The common color delta is
removed from the helicity amplitudes. The averaged value includes final
colors and helicities and divides by the initial multiplicities. Supply
the phase space, flux and any identical-particle factor separately.
Only the leading quark loop contribution is computed here. A six-leg
extension for two gluons and four photons with massive quarks is
experimental and has not undergone the four-point MadLoop validation.

## Two massive final particles

The same interface accepts ggzz, ggww and gghh. The output contains
36 helicities for two massive vectors and four for two scalars. For ggww,
put W+ before W-. Set the Higgs mass with the fourth constructor argument
(from the model if omitted). The charged-current calculation uses the three diagonal
quark doublets with identity mixing. A transition changes both the mass
in the spin sum and the mass in the argument of the tensor integral.
For a scalar insertion neither end is flipped. A massless quark has zero
Yukawa coupling but still contributes to vector processes.

The returned helicities include the coherent Higgs exchange for all three
channels. The scalar_exchange vector gives just that contribution with the
same color and phases. Subtract it before squaring to isolate the boxes.
Do not use a zero-width exchange on its pole. No W or Z decay, parton
distribution or higher-order correction is implied.

At cos(theta) = 0.6, use outgoing momenta (E, ±0.8p, 0, ±0.6p)
with E half the partonic energy and p the three-momentum magnitude.
Using the parameters in the example above gives

| Channel | Energy in GeV | Averaged square |
| --- | ---: | ---: |
| ggzz | 250 | 1.99304370262e-4 |
| ggww | 250 | 1.87900428199e-4 |
| gghh | 400 | 3.23997976177e-5 |

See the [MadLoop test](../../tests/checks/sm-loop-madloop/README.md)
to generate independent amplitudes, check fixed helicities and spin sums,
and isolate the Higgs contribution. See the [CalcHEP and MadEvent
instructions](SM-loop-hosts.md) to integrate HEPCAT's widths and partonic
cross sections with both host programs.

## Inclusive QCD corrections to light-quark currents

The charged and neutral nonsinglet currents are a different check. A
nonzero Born amplitude interferes with the virtual correction. Use the
first two quark generations in the massless limit, zero widths and
identity mixing. There are no electroweak corrections in this mode.

From the repository root with the native build configured,

~~~sh
cmake --build "$b" -j2 --target hepcat-sm-current test_sm_current test_sm_vacuum
ctest --test-dir "$b" -R '^sm_(current|vacuum)$' --output-on-failure
"$b/hepcat-sm-current" models zup 91.188 80.41900244575616 0.0075467711139788835 0.118 --terms
~~~

The arguments are models directory, channel, MZ, MW, alpha and alpha_s.
Use zup, zdown, zcharm, zstrange, wud or wcs. By default the program
prints the inclusive weight in GeV squared and the width in GeV. For
zup these are 1379.73209476 and 0.301014364587. The weight includes
the parent spin average and final spin and color sums. With --terms it
appends the Born weight, the double pole, single pole and finite part
of the relative virtual interference, the same three coefficients of
the integrated dipoles and the subtracted real integral. Append a
scale mu in GeV after --terms to change it from the parent mass.
Keep alpha_s fixed when testing the explicit logarithms.

In [C++](../../csource/sm_current.hpp) call quark_current(sm, "d", "u", inputs)
for W+ or quark_current(sm, "u", "u", inputs) for Z. Use the parameters in
[the two-point calculation](SM-vacuum.md). The calculation contracts the
two-particle cut using scalar pairings of alternating spinor insertions.
A closed metric contraction carries 4−2ε. The cut coefficient multiplies
the massless bubble. See [Gehrmann et al., Eq. 2.20](https://arxiv.org/abs/1004.3653)
for the form factor and [Catani and Seymour, Appendix D](https://arxiv.org/abs/hep-ph/9605323)
for the infrared convention. With the common factor
C_F alpha_s/(2π) and (4π)^ε/Γ(1−ε) stripped, at mu=M the virtual
coefficients are (−2, −3, π²−8) and the integrated dipoles give
(2, 3, 10−π²). The real remainder integrates to −1/2. After
restoring the coupling the inclusive correction is alpha_s/π.

The [spinor test](../../tests/checks/sm-current.cpp) checks the cut,
the real-emission spin sum, the gluon Ward identity, the subtracted
energy distribution and the scale dependence. Use the independent
[MadLoop driver](../../tests/checks/sm-current-madloop/README.md)
to compare all six Born and virtual terms at three scales.
The two-body current export integrates inclusive widths only. The
[three-body driver](SM-loop-hosts.md#real-gluon-radiation-and-an-invariant-mass-jet-cut)
integrates the finite real remainder, the resolved three-parton width
and the subtracted two-jet contribution. It combines them with the
finite virtual and integrated terms. See the
[independent MadGraph real checks](../../tests/checks/sm-current-madloop/README.md)
for the separate real-emission comparisons. Neither program generates
showered or unweighted events.
