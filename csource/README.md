# Native amplitude generation, reduction, completion and validation

Include [hepcat.hpp](hepcat.hpp) and link against the CMake target
`hepcat_reduce`. The header gives you the amplitude, model, spinor identity,
and validation interfaces, including SPINAS export and the CalcHEP and
MadGraph integrations. It prints the HEPCAT version and a short welcome
message once at program startup on standard error, leaving standard output
available for calculation results.

For a model-1 one-loop calculation from an all-incoming list of two to
four particles, link `hepcat_one_loop` and call
`auto loop = hepcat::construct_one_loop({"G","G","Z","h"}, sm);`.
Use `loop.symbolic()` for a coefficient and `loop.write_spinas(dir)` for
the numerical project. [Build and run the example](../Documentation/Source/SM-one-loop-catalog.md)
with its model inputs, spin selections and integration cuts.
For quark Yukawa couplings see [running masses at NLO](../Documentation/Source/SM-loop-hosts.md#run-the-quark-yukawa-couplings).
Use `auto y = hepcat::sm_loop::running_yukawas::at(sm, 500);` with
[`sm_yukawa.hpp`](sm_yukawa.hpp). The expressions returned by
`sew_boson_pair_qcd(sm, "hh", "u", y)` and
`sew_scalar_decay_qcd(sm, "u", -1, -1, y)` have fields `tree` and
`qcd` with the scalar counterterms included in the virtual amplitude.
For the electroweak interference use the original electroweak Born
amplitude. The generated integration hosts handle both terms.

Separate native targets cover [massive QED at one loop](../Documentation/Source/QED-one-loop.md)
and [Higgs decays, gluon fusion, fermion self-energies and light-quark
currents at one loop](../Documentation/Source/SM-one-loop.md).
The [two-point example](../Documentation/Source/SM-two-point.md) covers the
elementary SM, including the [gluon exchange coefficient](../Documentation/Source/SM-gluon-cut.md).
For [the hZZ and hWW vertices](../Documentation/Source/SM-scalar-vectors.md) see the two spin projections.
For [four-Higgs scattering](../Documentation/Source/SM-four-Higgs.md) see the model-mass SPINAS export and the signed test.
For [the three-Higgs vertex](../Documentation/Source/SM-cubic-scalar.md) see the analytic continuation of the equal-mass triangle.
For [loop-induced Higgs decays](../Documentation/Source/SM-radiative-higgs.md) see
the mass-dependent spinor expressions, direct complex tests and SPINAS export.
For [static electromagnetic moments](../Documentation/Source/SM-static-moment.md) see the
charge subtraction and the two-component magnetic vertex for all nine charged fermions.
For [three-point exclusions](../Documentation/Source/SM-three-zero.md) see the exchange,
color and charge tests at threshold or closed kinematics.
For [closed top vertices](../Documentation/Source/SM-closed-pair.md) see the analytic spin projection.
For [charged fermion decays](../Documentation/Source/SM-decay-current.md) see the
model-mass helicity amplitudes and their rotating SPINAS project.
For [neutral chiral decays](../Documentation/Source/SM-neutral-decay.md) see
the signed symbolic amplitudes and the
[spin and exchange test](../Documentation/Source/SM-decay-selection.md).
For two open lines see [electroweak four-fermion scattering](../Documentation/Source/SM-four-fermion.md),
[massive pair production](../Documentation/Source/SM-massive-pair.md),
[distinct neutral-current channels with neutrino beams](../Documentation/Source/SM-neutral-pair.md),
[the virtual gluon with charged or neutrino beams](../Documentation/Source/SM-pair-gluon.md),
[model-mass radiation](../Documentation/Source/SM-pair-photon.md),
[virtual photons and inclusive rates](../Documentation/Source/SM-pair-virtual.md),
[closed fermion loops with both external masses](../Documentation/Source/SM-pair-closed.md),
[massive weak exchanges including canceled denominators](../Documentation/Source/SM-pair-weak-box.md),
[weak vertices with two internal fermions](../Documentation/Source/SM-pair-weak-vertex.md),
[weak vertices with two internal bosons](../Documentation/Source/SM-pair-boson-vertex.md),
[the renormalized weak pair amplitude](../Documentation/Source/SM-pair-weak.md),
[the electroweak cross section with real photons](../Documentation/Source/SM-pair-nlo.md) and
[SPINAS output for both beams](../Documentation/Source/SM-pair-spinas.md).
For external W bosons, see [closed fermion loops in W pair production](../Documentation/Source/SM-ww-closed.md),
[the open charged current](../Documentation/Source/SM-ww-current.md),
[the incoming neutral vertex and shifts](../Documentation/Source/SM-ww-neutral.md),
[the outgoing vertices and real photon emission](../Documentation/Source/SM-ww-outgoing.md),
[the complete virtual amplitude](../Documentation/Source/SM-ww-virtual.md)
and [the generated W pair project](../Documentation/Source/SM-ww-spinas.md).
The [open-line example](../Documentation/Source/SM-open-line.md) derives
the neutral and charged current QCD corrections, includes real radiation,
and checks color interference in a finite gluon loop.
Use [the electroweak current example](../Documentation/Source/SM-ew-current.md)
for chiral W and Z decays with massless daughters. For Higgs, W, Z and top
decays with massive fermions, see [massive currents and photon emission](../Documentation/Source/SM-massive-current.md).
The [three-jet
current](../Documentation/Source/SM-three-jet.md) includes the finite strong
correction. [Initial-state subtraction](../Documentation/Source/SM-initial.md)
covers crossed massless splittings and the PDF convolution kernels.
The [one-loop formula examples](../Documentation/Source/One-loop-formulas.md)
show how to keep the spinor products and scalar integrals symbolic, print
LaTeX and Mathematica, and generate the supported SPINAS examples.
The [one-loop sewing generator](../Documentation/Source/SM-one-loop.md#generate-loop-configurations)
enumerates the allowed cycles, attached trees, momentum routings and signs
directly from the constructive model. Use it independently of loop integration.
The [electroweak two-point example](../Documentation/Source/SM-ew.md) computes pole and coupling counterterms from the sewn products.
The [SM host examples](../Documentation/Source/SM-loop-hosts.md) integrate
the supported processes in CalcHEP and MadEvent.
Both guides include the build commands, conventions and validation checks.

`hepcat::amp_expression` holds a symbolic expression, the ordered external masses, and any internal numerator shells declared for that expression. Its particle count is the length of the mass list. Labels start at 1 and all momenta are incoming. Construct it once, then call `amp.reduce()` to simplify it in place. To keep the original for comparison, copy the object before reduction. Copies share their stored expression nodes. An ordinary native process needs no Wolfram installation.

```cpp
#include "hepcat.hpp"
#include <iostream>

int main() {
    hepcat::amp_expression amp(
        "MomProd[1,3]", {"me", "me", "0", "0"}, {{{1, 3}, "me"}});
    amp.reduce();
    std::cout << amp.str() << '\n';
    if (auto remainder = amp.discarded_remainder())
        std::cout << remainder->str() << '\n';
}
```

Here the numerator shell is $(p_1+p_3)^2=m_e^2$. Since $p_1^2=m_e^2$ and $p_3^2=0$, the reduced dot product is zero. Its off-cut remainder is `MomProd[1,3]`. Omit the third constructor argument to use external masses and momentum conservation alone. The optional C interface is in [hepcat.h](hepcat.h), with a runnable short example in [c_api_test.c](c_api_test.c).

When a calculation has already built its result in an `Algebra` arena, use
`amp_expression(arena, root, external_masses)`. It copies the reachable nodes
while retaining shared subexpressions, so a large sum need not be expanded into text.

When the expression has only external on-shell conditions, `expr.reduce()`
also looks for adjacent momenta in a spinor chain that can cancel a
propagator. For example, let $i$ be massless and $K=Q-p_i-p_b$. Then

$$
\frac{\langle i|K Q|j\rangle}{Q^2}
 = \langle i j\rangle - \frac{\langle i|p_b Q|j\rangle}{Q^2}.
$$

The first term can cancel a contribution from another attachment order.
The second still has a pole. The reducer keeps both until it has combined
the terms. This uses the external spinor equation and momentum conservation,
with the same signs when the complementary momentum is used for the pole.
The pass requires a matching massless propagator without a width in the
same product. It never sets an internal momentum on shell.

The search works on the original spinor chains within fixed expansion
limits. It keeps the ordinary reduction unless the alternative lowers the
complexity score without increasing the leaf count. For a sewn process,
copy the final expression and call `reduce()` on the copy to try this
extra simplification. This keeps the original available for signed checks.

A catalog calculation can supply `construct_options::symmetry_candidates` with
spinor expressions obtained by transforming an already constructed process.
The constructor generates the target's own lower-point products and checks
the signed residues, high-energy bound, locality and reference independence.
A nonzero lower-point residue fixes any overall rational normalization, including the crossing sign. The other checks use independent samples. If every image fails, ordinary construction
continues. An attached Feynman model is consulted during final validation.

## Calculate one-loop amplitudes in massive QED

The optional target `hepcat_qed_loop` uses two-component spinors to join
tree currents around one cycle. Include [qed_loop_amplitude.hpp](qed_loop_amplitude.hpp)
for `hepcat::qed_loop::one_loop`, or [qed_loop.hpp](qed_loop.hpp) for the
two-point coefficients and independent dispersive check. See the
[worked example and conventions](../Documentation/Source/QED-one-loop.md)
for external states, renormalization, numerical contours, resource limits
and tests.

With `-DHEPCAT_QED_NLO=ON` the [fixed-order QED provider](../Documentation/Source/QED-one-loop.md#four-point-rates-at-fixed-order)
supports two to five final particles at Born level and one additional
photon at NLO in MadEvent and CalcHEP.
It requires COLLIER and a compatible Fortran compiler. The 30 charged reactions
include the photonic NLO correction. Four- and six-photon scattering
start with a loop square. See the [higher-point examples](../Documentation/Source/QED-one-loop.md#five--six--and-seven-point-rates).

## Read, publish or reuse an expression

| In C++ | Notebook output | Use |
| --- | --- | --- |
| `expr.plain_text()` | `.txt` | Read spinor chains such as `[213>` and denominators such as `s_13 - Me^2` in the terminal. |
| `expr.latex()` | `.tex` | Include the math fragment inside an equation in a paper. It supplies its brackets, fractions, masses, indices and color factors. You choose the equation numbers and line breaks. |
| `expr.mathematica()` | `.wl` | After loading HEPCAT, use `pair = Get["amplitude.wl"]` to recover `{massRules, expression}`. The rules include declared diagram-local conditions. Use `expr.mathematica(false)` for the expression alone. |
| `expr.str()` | `.expr` | Read the exact native expression back into `amp_expression` with the original masses and any applicable shells. |
| `write_spinas_process(...)` | SPINAS project | Export one or more helicity expressions with their model and physical incoming legs as numerical C++. |

A reduced expression with repeated external masses can have a compact permutation sum. HEPCAT checks the action of adjacent leg swaps on every signed term, including spinor-chain reversal signs. When the sum shortens the formula, `plain_text()` and `latex()` print one summand and the legs to permute. Use `permutation_form()` to retrieve that summand in native syntax and the number of distinct terms represented by each orbit. The sum runs over every permutation with its normalization included. The complexity reported by `complexity()` is the weight of the full expression.

For two independent sets of identical legs, `grouped_permutation_form()` returns the leg groups and one summand. Sum over every permutation within each group. The older `permutation_form()` expands the additional groups into its summand for callers that loop over one group.

For identical fermions, `signed_permutation_form()` returns a summand, symmetric and alternating leg groups, and an optional `joint_exchange`. If the exchange is present, start with the summand plus `joint_exchange->sign` times its image with all listed pairs exchanged simultaneously. Then sum over permutations in each group, multiplying by the sign of every alternating permutation. Spin labels move with the momenta. The unsigned accessors expand all signed operations automatically. A completed polynomial can also reveal independent antisymmetric pairs directly. The reducer exchanges spinors, momenta and propagators together and checks every signed monomial. It divides representatives fixed by a subgroup by the size of that subgroup. The plain-text and LaTeX forms display the summand with the proven exchanges.

`complexity()` scores the full elementary expression. `permutation_summand_complexity()` gives the score inside the displayed sum, or an empty optional when there is no compact permutation form. The QED C++ notebook reports both scores and checks its historical thresholds against the elementary score.

For large products, `complexity()` can score the expanded expression without
storing every term at once. It puts the powers of each factor in a common
order and combines equal monomials across all summands with exact rational
arithmetic. Terms whose coefficients cancel contribute zero. This changes
only how the score is computed. The stored expression stays factored.
If the remaining work exceeds the scoring limits, the function still
reports a resource limit instead of estimating a score from the leaf count.

For a certified signed sum, the reducer can also combine terms related by a Bose exchange, a Fermi exchange or a simultaneous line reversal. It may apply the identity inside a product when the exchange leaves the other factors invariant. It keeps a rewrite only when the summand has fewer leaves and its weighted complexity is at least as good.

The Wolfram export preserves each model parameter's name, scope and type. To
combine it with a separate Mathematica `ReadModel`, give both readers the
same scope. For example, obtain it with `ModelParameter[qed, "Me"][[2]]`
in Mathematica and pass that string as the third argument to the C++ `model`
constructor. For an existing export, bind its particular native scope to the
corresponding loaded model.

```wolfram
With[{source = "native-..."},  (* copy the scope from the exported file *)
  pair /. ModelParameter[name_, source, _] :> ModelParameter[qed, name]]
```

## Try an identity in C++

Use `reduce()` for automatic simplification. During a derivation, direct the
next step yourself. For example, a scalar product multiplying a chain can be
inserted into that chain using the Clifford anticommutator. This can expose
a cancellation with the next term.

```cpp
using namespace hepcat;
identity_options search;
search.rule = identity_rule::dot_into_chain;
for (const auto& move : expr.identity_candidates(search)) {
    const auto size = expr.preview_identity(move);
    std::cout << move.description() << "   complexity " << size.complexity
              << ", leaves " << size.leaves << '\n';
}
```

Use `auto next = expr.apply_identity(move)` to keep an alternative. The input
retains its original value. For options and rule names see [identities.hpp](identities.hpp).
You can restrict enumeration to one subtree (zero-based argument indices),
cap the number of moves, or exclude expansion rules. Applying a move rebuilds
the chosen occurrence even if another occurrence shares the same underlying
nodes. Re-enumerate after modifying the expression.

Use `expr.check_identity(next, options)` to evaluate both signed expressions
independently in exact arithmetic at sampled conserved four-dimensional
kinematics for four or more external legs. External masses are on shell and
internal propagators are free. The report distinguishes agreement at the
sampled points, a mismatch, and an unresolved calculation. Record the seed
to repeat the check. You can also supply a formula you entered by hand with
the same ordered external masses. The default varies free scalar parameters
independently. Supply rational parameter values for a relation specific to a
model, and give the external color representations for colored expressions.
Unsupported functions or radicals outside the chart's coefficient field
produce an unresolved result. For the final process, run the full validations.

The [worked six-point QED derivation](../tests/Spinor-identity-derivation.cpp)
starts by sewing lower-point amplitudes across the physical cuts exposed
by shifting two photons of opposite helicity. It previews common-factor extractions,
applies an improving edit, and reduces the spinor chains. Each step includes
a signed check, followed by a comparison with the constructive amplitude in
model 4 at fresh kinematic points. Run it from the repository root.

```sh
cmake -S csource -B tests/results/native-reduce-build -DCMAKE_BUILD_TYPE=Release
cmake --build tests/results/native-reduce-build --target hepcat-derive-example --parallel
tests/results/native-reduce-build/hepcat-derive-example models
```

## Construct an amplitude in C++

Start with the [worked QED examples](../examples/README.md) for construction, catalog lookup,
validation and SPINAS export. The native exporter defaults to `spinas_code_style::optimized`.
Set `spinas_export_options::code_style` to `spinas_code_style::readable` to emit
named SPINAS products such as `a12a.v(ds1, ds2)`, named propagator denominators,
one formula per helicity, and straightforward spin loops. Chains with compound
momentum insertions use explicit chiral matrices. Both styles use the same
polarized and spin-summed API.

Tell the optimized exporter how often you expect to sum the external
spins. For a million phase-space points with one call to `amp2()` per point,
use the following settings with your model `vertices` and helicity `family`.

```cpp
hepcat::spinas_export_options options;
options.name = "scattering";
options.expected_spin_sums = 1'000'000;
auto project = hepcat::write_spinas_process(
    "tests/results/scattering", vertices, family, options);
```

Each call to `spin_sum()` or `amp2()` counts once per massless helicity row.
The default is 100,000 calls per row. Set `expected_spin_sums` to zero for
polarized work. You can still call the spin sums. `max_spin_coefficients`
limits the optional spin projection workspace per schedule. The default
allows 4,194,304 coefficients on the graph path. The compiled path caps
its schedules at 262,144. Set it to zero to skip these projections.
The compiled exporter makes the following additional choices.

For each row in `project.helicities`, the corresponding entry in
`project.spin_plans` reports the chosen `method` and `workspace_coefficients`.
The methods are explicit loops (`scalar`), nested loops that share partial
results (`staged`), all spin coefficients at once (`tensor`) or a subset
at a time (`tiled`). The dedicated `color` program has no cost estimate.
The exporter estimates the extra cost of generating and compiling code
beyond the polarized evaluator, plus the cost of repeated spin sums.
Compare `generation_ns + compilation_ns + expected_spin_sums * evaluation_ns`
with `expected_spin_sums * scalar_ns` for explicit summation. These are
heuristic estimates in nanoseconds. Both exclude common kinematic setup
and color contractions.
The C++ validation examples use `external_options::expected_spin_sums()`
to count the planned fixed and summed comparisons.
The choice leaves the symbolic amplitude and its internal spin contractions
unchanged.

For a polynomial in massive spinors, the optimized exporter can evaluate
`spin_sum()` and `amp2()` by carrying only the spin labels that occur in
each partial product. For instance, the two columns of a massive vector
give three coefficients when multiplied. The middle one is
`a_minus*b_plus + a_plus*b_minus`. It contributes half its squared norm
after all terms in that spin state have interfered. The exporter also
extracts repeated spinor factors from sums and keeps the full color metric.
The compiler first builds a schedule for each helicity. A second cost
comparison considers sharing products across helicities. Each row still
contributes its own squared norm. For a large color basis, the exporter
can address inputs and temporary values in a single reusable workspace.
The polarized calls retain their individual spin assignments. Instructions
and spin-index maps share a single storage budget. The bound on temporary
spin coefficients is independent of that budget. When a full spin tensor would exceed the budget, the
exporter can evaluate one or more external spin projections at a time.
Both contributions to a longitudinal polarization enter the same
coefficient before squaring. If no schedule fits, the explicit spin loop
remains available. The other helicities can still use their schedules
unless a common numerical stability check requires the whole family.

Two opposite helicities can share a squared result **at the same point**
if the exporter verifies conjugation of their spinor expressions up to
one common sign, including crossing and the color basis. It only uses
this shortcut for real parameters and real propagators. A nonzero width
or a complex coupling restores separate evaluations. The entries in
`project.conjugate_partners` identify the partner row, or the row itself
if unpaired. `project.shared_spin_operations` counts operations removed
when a combined schedule wins. An empty partner table means no pairing
was attempted.

When the two expressions differ in how they are factored, the exporter
cancels matching terms and expands one sum in each remaining product.
It repeats this comparison within a shared work limit. Only an exact zero
in the difference (or the sum for an overall minus sign) permits reuse.
Reaching the limit leaves both helicities in the calculation. This check
uses only the supplied spinor expressions. Both polarized evaluators
remain available.

For large tables of spinor products with a massless vector and higher
massive spins, the optimized evaluator reads each distinct SPINAS spinor
and momentum matrix once per point. Chains with the same initial sequence
share intermediate products within the workspace limit.

#### Evaluating large expressions directly

[Direct SPINAS evaluation](../Documentation/Source/SPINAS-graph.md) uses
`hepcat::numerical_process` to evaluate a family in memory. This avoids
compiling a large C++ function for each helicity. The standalone exporter
can also write the arithmetic operations to `process.hcg` and compile a
small reader. Keep the data file with the exported process.

`options.numerical_method` defaults to `hepcat::NumericalMethod::Automatic`.
For optimized exports HEPCAT estimates the cost of building the process
and evaluating `options.expected_spin_sums` sums (100,000 by default).
Small processes keep the compiled path. For larger families the decision
uses the shared operations across all emitted helicities, the color basis
and the massive spins. Increasing the expected number of sums can favor
compiling the arithmetic once. Large source estimates and the
`graph_leaf_threshold` limit favor the compact reader.
Use `NumericalMethod::Compiled` or `NumericalMethod::Graph` to specify a
method. The returned `project.numerical_method` records which one ran.

#### Integrating over identical final particles

Use `amp2()` for pointwise comparisons, event weights and ordinary integration.
Only for an integral over the full labeled phase space with cuts and
weights invariant under exchange of identical outgoing particles, you
can instead call `integration_amp2()`. For example, the two assignments
`+-` and `-+` of identical outgoing photons have the same integral after
interchanging their momenta. One representative can enter twice. Every
representative contains the full coherent amplitude, including exchange
terms. The two assignments can have different values at a given point.
Keep the full sum if the integration region orders the particles or
assigns a special role to one of them.

The exporter compares the work for representative rows with the best
pointwise schedule. `project.integration_multiplicities` lists the
candidate counts before conjugation. It is empty when grouping is
disabled. The normalized call already includes the same incoming averages
and final symmetry factor as `amp2()`. The corresponding unnormalized
call is `integration_spin_sum()`. Neither the validation drivers nor the
MadEvent bridge assume a symmetric observable.

Sewing collects terms with identical open spinor factors before contracting
an internal line. For example, two terms proportional to the same pair
of open chains can share one projection even when their propagators differ.
The propagators, relative signs and color factors remain in the coefficients.
When all four products are present with compatible weights, the two sides
can be grouped as $(A^I+B^I)(C_I+D_I)$. If $A^I=x L^I$ and $B^I=y L^I$,
the coefficient $x+y$ factors out and only $L^I C_I$ and $L^I D_I$ remain
to contract. Four distinct pairs can still require all four contractions.
For a large sum containing both ends of a vector contraction, sewing can
also group repeated pairs before applying the projector. The planner
leaves smaller spin sums in their original order so that independent
external spin factors can still be reused. Sewing eliminates the internal
index before export. The spin schedules above concern the external states
only.

For each MadGraph helicity row, the massless helicities are held fixed
while the massive spins are summed. When the exporter has a spin schedule,
the validator calls the generated `fixed_helicity_spin_sum(spins)` for that
row. It uses the physical massless helicities in the original leg order
and ignores the massive spin entries. The result includes the color sum.
The validator applies the initial averages and identical-particle factor
once, just as it does for an explicit sum of `amp_squared(spins)`.
For a matched binary128 replay, the generated library can likewise sum the
massive spins after setting the momenta once. Older libraries still provide
one spin state per call.
For massive vectors or a massive fermion pair with identical photons,
inverse spinor products can
make individual projections sensitive to cancellation. In this case the
optimized spin sum carries a roundoff estimate for each spin projection.
Large individual spin tensors can bound a complex magnitude by the sum
of the absolute values of its real and imaginary parts in this estimate.
The final cancellation test still uses the ordinary magnitude and the
same tolerance.
For a spin sum the code first estimates the error in the requested sum
of squared norms. A very small projection can have a large relative
error with negligible effect on that sum. If the aggregate estimate is
inconclusive, the code tries allowed exchanges of identical massless bosons. Each exchange permutes the momenta and the
massless helicities together. The massive spin labels stay in the same
order, so one evaluation supplies every projection that needs a retry.
Each projection keeps its own best result and stops at the same error
threshold as before. The longitudinal weights enter the sum once.
If some helicity rows lack error estimates, the code retains individual
retries through `amp_squared`. Exports without a spin schedule still
use explicit summation.

The native C++ MadEvent bridge also uses this sum for supported colorless
tree processes. Keep `nhel = 0`. HEPCAT checks the generated helicity table
before replacing a complete block of massive spins by one call for each
massless helicity. The individual photon weights are still available for
event generation. A direct `MATRIX` call still returns a single spin choice.
The spin average and identical-particle factor are applied once by MadEvent.
Regenerate a project to pick up this change. A new build directory preserves
the previous cards and events.

### Widths in numerical runs

The SM vertex and amplitude models define `wZ`, `wW`, `wt` and `wh` in GeV.
The defaults are 2.4955, 2.14, 1.42 and 0.0030, respectively, from the
[PDG boson tables](https://pdg.lbl.gov/2026/tables/rpp2026-sum-gauge-higgs-bosons.pdf)
and [quark tables](https://pdg.lbl.gov/2026/tables/rpp2026-sum-quarks.pdf).
The Higgs value comes from the indirect fit assuming the same effective
couplings on and off shell. Change these parameters in CalcHEP or edit
the corresponding `DECAY` entries in MadEvent's `Cards/param_card.dat`.

At numerical export, `PropDen[Q,M]` uses the width attached to the symbolic
mass in the model. If several particles share that mass but have different
widths, supply the third argument explicitly. `PropDen[Q,M,0]` always keeps
the zero-width denominator. A nonzero width adds \(i M \Gamma\) to
\(Q^2-M^2\). This is a fixed-width prescription. It can disturb cancellations
in gauge amplitudes, especially away from resonances. For the zero-width
tree result, set the relevant widths to zero or call
`set_widths_enabled(false)` before `set_momenta`. Independent validation
does this on a private copy and leaves the numerical session unchanged.
The MadGraph reference and the separate `amp2()` check keep their own
spin sums. Rebuild the native library and re-export a process to use the
new code in a previously generated project.

See the [spin sum benchmark](../tests/benchmarks/sm-spin-sum.cpp) for a
comparison with an explicit sum over the polarized calls.

For large helicity families the generated CMake project compiles groups of
helicity functions separately, so a compiler can finish one group and release
its memory. The complete formula source remains in `process.cpp`. The native
export option `compilation_unit_bytes` sets the target group size (512 KiB
by default). Grouping starts above twice this size and keeps each helicity
function with its spin stages. Set the option to zero for a single compiler
unit. Use `cmake --build build --parallel 2` for a two-job build, or
`--parallel 1` when memory is tight. For a validation build where Clang runs out of memory
even on one helicity, configure with
`-DCMAKE_BUILD_TYPE=Release -DCMAKE_CXX_FLAGS_RELEASE="-O1 -fno-inline-functions -DNDEBUG"`.
Record these flags separately when comparing numerical evaluation times.

From the repository root, build the native executable and list the QED examples.

```sh
cmake -S csource -B tests/results/native-reduce-build -DCMAKE_BUILD_TYPE=Release
cmake --build tests/results/native-reduce-build --parallel
tests/results/native-reduce-build/hepcat-qed --list
```

The C++ equivalent of the notebook's construction call returns the reduced, mass-tagged expression. An optional third model supplies independently generated off-shell Feynman diagrams.

```cpp
#include "hepcat.hpp"
#include <iostream>

int main() {
    hepcat::model vertices("models", 3), channels("models", 4);
    hepcat::model feynman("tests/reference-models/calchep", 2);
    hepcat::amplitude amp({"e", "E", "A.+", "A.+", "A.-"}, vertices, channels, feynman);
    hepcat::construct_options options;
    options.progress = [](const std::string& stage) { std::cout << stage << '\n'; };
    const auto& result = amp.construct(options);
    std::cout << result.str() << "\nComplexity " << result.complexity() << '\n';
    for (const auto& [stage, seconds] : amp.last_construction().seconds)
        std::cout << stage << "  " << seconds << " s\n";
}
```

The call generates and reduces the tree diagrams and factorization products, completes the residues and fixed-angle high-energy behavior, reduces the final expression and validates it. It publishes the result once all required checks pass. A failed check throws `construction_validation_error` with its report. A previously successful result remains available after a failed attempt. Physical poles are the default. To reproduce the QED spurious-pole construction, use factorization model 5 and set `options.pole_preference = hepcat::generation_references::cyclic`.

### Run the full QED catalog and its external comparisons

Both C++ notebooks save each amplitude in the four expression formats above. The terminal shows short amplitudes inline. Each validation table gives the check, its outcome and the number of checks or phase-space points covered.

The [QED catalog runner](../tests/QED-catalog-runner.cpp) constructs each selected amplitude with `amplitude::construct`. To validate the catalog entry itself, pass `--retrieve`. This calls `model::retrieve_amplitude` on model 4 (physical poles) or model 5 (spurious poles) and passes the returned expression to `amplitude::validate`. The catalog covers four through nine points. Ten-point construction can be selected with `--legs 10`.

```sh
tests/results/native-reduce-build/hepcat-qed --family eeAA --preference physical \
  --spinas ../spinas --calchep ../CalcHEP/calchep_3.9.2 --madgraph ../MadGraph
```

Use `--workers 2` to run CalcHEP and MadGraph concurrently. With only MadGraph
selected, two workers compare consecutive halves of the same seeded sample.
The C++ entry point uses `external_options::workers`. Its default of zero
uses up to two workers. Use one worker to time a serial run.

The generated MadGraph validator accepts `--workers N` directly. It builds
the reference once, gives each worker private Fortran and SPINAS state,
and sets the momenta once per point for all fixed helicities and the sum.
It uses at most 64 workers and can use fewer when the loader shares library
images. The exhaustive MadGraph spin sum remains independent of the fixed
rows. The merged report preserves the first failing point, counts and
maximum errors in sample order. For complete families, the precision checks
revisit the native discrepancies and carry forward the measured errors
of the other points. CalcHEP still prepares separate processes for ranges
of at least 10,000 points.

Point `--calchep` to the CalcHEP installation and `--madgraph` to MadGraph. Use `--python` if MadGraph needs a particular interpreter. With `--construct-only`, the program runs the native checks including the signed Feynman comparison. Each invocation creates a new directory in `tests/results/spinas-output` with the amplitudes, scores and fresh validation reports. The examples can start with that directory absent.

The generated process evaluates a signed momentum sum and each required chiral matrix once in `set_momenta`. For chains that begin with the same external spinor and ordered matrix insertions, it also shares the resulting two-component spinor. For example, both $\langle a|Q|b]$ and $\langle a|Q|c]$ use the same $\langle a|Q$. The endpoint spin, chirality, crossing signs and order of insertions enter the calculation. $Q$ can be off shell.

Spin-independent scalar coefficients are shared among polarization assignments. With three or more massive spinning legs, the writer also caches contractions whose only spin dependence is one external spinor slot. Each such contraction has two values. The cache holds at most 4,096 of these contractions per process. Components that track numerical conditioning retain their arithmetic and error propagation. The QED benchmark's operand-table compiler uses sequential writes by default. Its optional compact layout reuses each arithmetic slot after its last read. The [rate replay](../tests/benchmarks/publication-qed/rate-study.md) measures the effect on complete rates and compares complex polarized amplitudes with the archived export.

For color singlets with three to twelve massive spin-half legs and no higher
massive spins, the exporter also considers staged spin loops. It orders
the loops according to which external spins each sum and product uses.
Once a partial result is available, every assignment of its spectator
spins can use it. The exporter compares this cost with the explicit loop
and any eligible tensor schedule. With several compatible endpoints, the writer can also retain a weighted Weyl spinor as its two complex coordinates and contract it with each endpoint. Its cost estimate includes both coordinates and each final contraction. Components with cancellation monitoring use spin scheduling with the original arithmetic and the usual permutation retry. The polarized entry point evaluates the requested spin assignment directly.

For large SU(3) color sums the exporter uses generator completeness and
counts closed fundamental color lines. It computes the exact inner products
of the color tensors once. Contracting this matrix with the complex spinor
coefficients includes interference between different tensors. For a requested
fixed color the generated program evaluates the corresponding weights on
demand. Smaller or unsupported color structures retain the explicit tables
when they fit the assignment limit.

The native writer supports color singlets, SU(3) triplets, antitriplets and adjoints. A colored process exposes the fixed-color amplitude as `amp(spins, colors)`, with each color numbered from zero. Its `amp_squared(spins)` contracts all color components coherently and `amp2()` also averages the incoming colors. Supply the helicity components and the zero-based incoming leg positions to `write_spinas_process`. Set the model and installation paths for each generator in `external_options`, call `write_external_project`, then `validate_external_project`. These C++ APIs are declared in [spinas_export.hpp](spinas_export.hpp) and [external_export.hpp](external_export.hpp). CalcHEP tests the polarization sum. For validation the build uses the standalone denominator helper from the selected CalcHEP sources. CalcHEP 3.9.2's optional micrOMEGAs helper indexes a 40-entry width array starting at one. A process with 40 or more distinct denominators can then acquire unintended widths. A binary-only installation that supplies this helper reports the affected process before evaluation. The native validator appends `-g0` to a private copy of the CalcHEP compiler flags for its temporary matrix library. This saves disk space when linking processes with thousands of squared diagrams and preserves the selected arithmetic and optimization settings. MadGraph tests each labeled massless helicity with massive spins summed, and checks the complete rate independently against the exported spin sum. For spurious-pole expressions with identical massless bosons, the generated squared-rate routine estimates cancellation and can choose a better-conditioned, Bose-equivalent ordering. The complex polarized amplitude keeps the original ordering and phase convention for use in spin correlations. Widths are disabled during comparisons. Both C++ notebook drivers default to 100,000 common phase-space points per family and engine. Use `--points N` to choose another sample size (minimum 10,000, or 100,000 in QED publication mode). At seven points the full families include all 32 ordered five-photon helicities, all eight ordered three-photon helicities with four fermions, and both single-photon helicities with six fermions. The exporter obtains permutations of identical photons from the constructed representatives. Selecting only the published five-positive-photon case runs a fixed-helicity MadGraph comparison.

For a single calculation, use `--family`, `--helicity` and `--construct-only`.
For supported colorless tree processes the CalcHEP and MadEvent integrations
use the same pointlike beam energy and acceptance by default. For example,
`options.integration_cuts["BeamEnergy"] = 250;` sets 250 GeV per beam, and
`options.integration_cuts["pta"] = 15;` sets a 15 GeV minimum photon transverse
momentum. Set `options.matched_integration_cuts = false;` to use the backend
defaults. Existing `external_options::photon_cuts` overrides are supported for
all-photon final states. See the [QED example](../examples/README.md) for
the default cuts, CalcHEP aliases and numerical integration commands.

An external Feynman model is used only after completion. An unresolved
residue or high-energy constraint is reported as a failed construction.
Earlier nine-point performance figures measured an off-shell evaluator
and have been withdrawn from the constructive results.

### Compare with the publication catalog

From the repository root, run the automatic construction and its signed benchmarks with

```sh
tests/results/native-reduce-build/hepcat-qed --root . --publication --construct-only
```

The run compares the constructed amplitudes with the selected HEPCAT model at 100,000 or more phase-space points. The publication preset uses seed 861811 unless overridden. Each row reports the complexity, leaf count, elapsed time and validation results. A larger expression is recorded separately from a failed physics check.

| Photon helicities | C++ physical | C++ spurious | Best published physical | Best published spurious |
| --- | ---: | ---: | ---: | ---: |
| Three photons, one opposite | 62 | 63 | 62 | 63 |
| Four photons, one opposite | 327 | 416 | 327 | 416 |
| Four photons, two of each | 692 | 712 | 692 | 712 |
| Four fermions and two opposite photons | 1,600 | 1,632 | 1,600 | 1,632 |
| Five positive photons | 820 | 920 | 820 | 1,160 |

The [publication reference and reproduction instructions](../tests/benchmarks/publication-qed/publication-catalog.md) identify the model conventions and the separate, earlier worked expressions. The [full comparison](../tests/benchmarks/publication-qed/complexities.tsv) gives the Wolfram-measured score and leaf count for each representation. On these 42 entries, 31 native weighted scores equal the validated catalog and 11 are lower. Ten native expressions have more Mathematica leaves despite meeting their weighted targets.

### Run the four-point Standard Model notebook in C++

The [SM four-point example](../tests/SM-4-point-construction.cpp) starts each construction from model 1's elementary interactions. It uses the notebook's all-incoming ordering for construction and its two incoming and two outgoing species for numerical export. The default inventory includes the three generations of fermions with the same diagonal flavor mixing as the notebook. Use `--notebook-only` to run precisely its 138 saved calculations in 78 export families. Use `--list` to see the family names.

```sh
cmake -S csource -B tests/results/native-reduce-build -DCMAKE_BUILD_TYPE=Release
cmake --build tests/results/native-reduce-build --target hepcat-sm-four-point
tests/results/native-reduce-build/hepcat-sm-four-point --family sm01_uUCc
tests/results/native-reduce-build/hepcat-sm-four-point
```

Each family produces the reduced expressions, their weighted complexity and syntax tree size, and a report for each check. The signed reference expressions are retrieved from SM model 2 for final validation. The constructor checks physical and spurious poles, fixed-angle growth and reference independence. By default it compares the amplitudes at 100,000 points against the saved expressions and the independent Feynman diagrams. SPINAS then runs the unpolarized CalcHEP comparison and both the polarized and summed MadGraph comparisons. A nonzero exit code indicates a failed check, an incomplete family or an expression exceeding either the notebook’s weighted complexity or its leaf count. The [validation inventory](../tests/benchmarks/native-sm-four-point/README.md) explains how the notebook and generation-expanded reference cases were obtained.

Each family directory contains one `.expr` file per constructed amplitude, `checks.txt`, `calchep-comparison.log`, and `madgraph-comparison.json`. For example, the first notebook amplitude is saved as `sm01_uUCc/sm01.expr` under the displayed run directory. Its parent contains `scores.tsv` for the whole run. The runner removes successful temporary builds after recording their results. When a precision replay is necessary, it retains the original residuals as well as the replay outcome.

Run from the repository root or pass `--root DIR`. By default the executable looks for the three external programs alongside HEPCAT. Set `--spinas DIR`, `--calchep DIR`, or `--madgraph DIR` to use another installation. Supply `--seed N` to repeat a draw. Each invocation prints its run directory under `tests/results/spinas-output/SM-4-point`, the same output area used by the Mathematica notebook. With `--construct-only` it runs the native checks and skips the two external programs.

For four massive vectors, the final reduction proposes shorter spinor tensors on each physical pole, then fits the remaining local term to the complete amplitude at generic kinematics. A candidate must also agree on 24 independent exact rational samples away from the poles. Colored amplitudes use an exact SU(3) tensor basis. The constructor completes each independent coefficient, recombines them, and validates the full amplitude including color interference. Once the color terms are back together, the four-point reducer factors common products, recognizes exact binomial squares, and tries collecting over existing propagators. It ranks equivalent candidates first by momentum-weighted complexity and then by expression size. This can shorten a printed formula even when the weighted score is already minimal among the candidates.

### Sew directly from an elementary model

For the SM use model 1. It contains 71 cubic interactions and the local
four-Higgs coupling. The QED elementary table is model 3. Neither requires
a sewing flag or a catalog of complete amplitudes.

```cpp
#include "hepcat.hpp"
#include <iostream>

int main() {
    hepcat::model sm("models", 1, "SM");
    hepcat::amplitude zz({"h", "h", "Z", "Z"}, sm);
    zz.construct();
    std::cout << zz.final_amplitude().plain_text() << '\n';
}
```

HEPCAT derives the scalar-vector and gauge terms from pairs of cubic
spinor products. Each cubic can participate in at most one local
contraction. In the SM the resulting nine local structures include the
four-Higgs coupling. To inspect the derived products explicitly call
`hepcat::make_sewing_model(sm)`. See the [spin sums and supported
interactions](../Documentation/Source/Cubic-sewing.md) for assumptions and
an example of the local term in hhZZ. The cubic amplitude is unchanged.
There is no high-energy fit during direct sewing.

For higher multiplicity, pass the complete lower amplitudes as an
optional third argument for validation.

```cpp
hepcat::model lower("models", 2, "SM", 5);
hepcat::amplitude six(std::vector<std::string>(6, "h"), sm, lower);
six.construct();
```

The physical-pole path shares prepared interactions across processes.
An explicit cyclic pole preference still selects cyclic construction.
The QED table retains its original `x` and `xt` expressions. The general
contraction opens those factors when it sews the amplitude.

Each residue needs the full sum over exchanged states. If an input is missing,
HEPCAT checks the other poles and lists the affected cuts and required
amplitudes in `amp.last_construction().validation.skipped_residues`. Six Higgs
bosons have ten cuts joining two four-point amplitudes and fifteen joining
three- and five-point amplitudes. The local four-Higgs interaction alone
checks none of these. A complete four-point table allows the first ten
checks. The full five-point catalog allows all 25. A skipped residue prevents
`passed()` from returning true. Use `passed_available()` to ask whether
every check that could be performed passed. A failed or unresolved check
still stops construction. The reference, spurious-pole, high-energy and
requested independent comparisons still run.

To force the constructive diagram method, use
`options.method = hepcat::reconstruction_method::diagrams` with the ordinary
elementary and lower models, or pass `--method diagrams` in the SM drivers.
This is the existing `ordinary` method. It does not build the result from
Feynman rules. The ordered reconstruction method currently starts at five
points. Its transverse shift requires enough independent momenta.

### Reproduce older sewing calculations

Previously generated restricted pairs and older catalogs with `SewingModel`
and `Sewing4` headers can still be read. To export a restricted pair for
comparison, build `hepcat-write-sewing-model` and run
`hepcat-write-sewing-model models 1 2 tests/results/sm-sewing`.
The second file carries a complete four-Higgs amplitude. HEPCAT extracts
the constant and checks the three exchange terms against the cubics.
The old nine-input comparison is available through the SM test driver.

To use the earlier lower-amplitude algorithm, supply the elementary model
and `lower.without_sewing_flags()` with
`options.method = hepcat::reconstruction_method::sewing`. This opt-out
works even with unmarked catalogs. It leaves the files
and the original model unchanged. Direct sewing groups model trees sharing a
physical channel and uses a product of complete lower amplitudes when the
product covers that group. It contracts the intermediate spin indices and
sews elementary vertices for the remaining trees, including contact vertices
and purely bosonic junctions. For example, two neutrino pairs and a tau pair
can couple to two Z bosons and a Higgs meeting at a ZZh amplitude.

At four points, two massless vectors of equal helicity can sometimes carry
both helicity weights in a single spinor monomial on a pair of physical poles.
HEPCAT tests each candidate against the complete signed sewn expression in
each color tensor, varying the external momenta, spins and model parameters.
For example, this reduces the bottom-quark pair with two positive-helicity
photons to one numerator term. The same reduction handles a gluon and a photon
and the two independent color coefficients of a gluon pair. If particles with
different masses can be exchanged in the same channel of a four-fermion or
fermion-vector process, HEPCAT also tries fitting the individual pole
numerators. The final validation compares the compact expression with the
original sewn result.

The spin sum depends on the actual cubic spinor amplitudes in the model.
A four-point exchange has a single internal pole, and the code keeps the
short spinor triangles of a minimal three-massive-vector interaction. At
higher multiplicity, the same cubic can be written as a cyclic sum of spinor
products with a momentum insertion to sew several channels in the same tree.
The code identifies this interaction by its six relative coefficients.
For example, a minimally coupled fermion pair can exchange a photon with a
charged vector pair. When one of those vectors is internal, the contraction
also retains its momentum along the attached current. This term can survive
for a charged weak current connecting unequal fermion masses. For amplitudes
with several open Dirac lines, exchanging their antifermion endpoints gives
the relative Grassmann sign, including when a vertex changes flavor.

The off-shell continuation of a lower amplitude can affect other residues.
For example, when several fermions radiate a gluon across a charged weak
interaction, two complete vector currents can cover all four individual
attachments. HEPCAT can choose these currents first if the intermediate leg
appears in their spinor endpoints and its explicit momentum is absent. The
choice is based on the lower amplitudes, the trees each cut covers and the
estimated cost of contracting its spin indices. Every continuation must pass
the signed residue checks. If a candidate misses a residue, the constructor
can try a different set of complete blocks before reopening the elementary
trees. A change of block order is identified by `/SpinContractionOrder` in
the factorization report. The lower-channel topologies used in this step are
also used to generate the independent on-shell residue targets.

#### Sewing across a massless vector

Starting at six points, a balanced cut can join two complete amplitudes
with at least four legs each. HEPCAT sums the allowed internal helicities
before replacing the trees on that cut. One helicity can vanish. If both
vanish, there is no product to substitute. The direct continuation
(`/MasslessVectorBlocks`) must also reproduce the residues on the other
cuts. If it fails, HEPCAT reopens the blocks.

When one side consists entirely of massless vectors, HEPCAT first tries
a common shift of a negative-helicity vector and a positive-helicity vector
on opposite sides of a cut. For example, in `c,C,G.-,G.-,G.+,G.-` it shifts
`[3|` to `[3| + z [5|` and `|5>` to `|5> - z |3>`. For each moving pole,
the two lower amplitudes are sewn at the value of `z` that puts this pole
on shell. The propagator outside that product uses the original momenta.
The sum includes every nonzero moving channel and retains the color tensors.
If any required product cannot be continued, HEPCAT rejects the sum.

A pure massless-vector amplitude can have nonzero three-point times
five-point products even when every four-point times four-point product
vanishes. In this situation the shift can use a three-point corner.
Each chiral three-point amplitude contributes only on its own complex
branch. In checking the pole, an unrelated bracket may accidentally
vanish on one sample. HEPCAT compares that denominator on other points
of the same branch before treating the sample as exceptional. A genuine
higher-order pole remains an error.

The report calls this route `/MasslessVectorContour`. The block count gives
the number of nonzero shifted products. Some poles stay fixed under the shift.
Their residues still have to agree, together with all the moving residues,
the cancellation of additional poles, reference independence and the
fixed-angle energy bound. These are sampled checks. The constructor skips
this route for an explicit contact interaction of the requested multiplicity,
a nonstandard energy bound, retained references or strictly physical poles.
Mixed matter processes keep their existing completion first.

For two four-point blocks, `+FourPointReduction` means that an on-shell
four-vector identity shortened the shifted product before the final sum.
For example, the numerator can be displayed as `[12]^2 <34>^2` over a
physical invariant. The original lower amplitudes still supply the residue
checks. A failed check restores the original products for another trial.

If the vector corner is still unreduced, the constructor can try one
exchange of two unshifted massless vectors of the same species with opposite
helicities. It constructs that ordering with the original shifted legs,
then interchanges the spinor, momentum and color labels in the result.
It keeps the alternative only if it has no more leaves, improves the
complexity or breaks a tie with fewer leaves, and passes the checks for
the original ordering. The report marks this choice with `+BoseExchange`.
A successful four-point reduction skips this extra construction.

#### Four-point matching for additional interactions

The following describes the older matching procedure for explicit additional
inputs and the check when discovering flags. The elementary SM and QED tables
use the cubic rules directly during construction. First sew the
elementary interactions, including any elementary contact already in the
model. Then compare this sum with the complete four-point amplitude. Define

$$
C_4 = \mathcal A_4 -
      \left(\sum_\text{exchanges}\mathcal A_{\text{sewn}}+
                         \mathcal A_{\text{elementary contact}}\right).
$$

Only the difference can be added as a new interaction. Inserting the full
four-point amplitude alongside the exchanges would count its poles twice.
The choice of continuation matters. A change proportional to
$P^2-m^2$ in a numerator cancels an exchange denominator and changes
$C_4$ even though the residue stays the same. We use the same continued
three-vector amplitude at the matching point and on all attached lines.

For example, each of the four vector legs can supply one angle spinor
and one square spinor. With the legs in their vertex order, the three
local pairings are

$$
\langle12\rangle[12]\langle34\rangle[34],\quad
\langle13\rangle[13]\langle24\rangle[24],\quad
\langle14\rangle[14]\langle23\rangle[23].
$$

The model supplies the couplings and mass factors. We fit rational
coefficients to the **signed four-point amplitude** at several conserved
kinematic points, then test fresh points and model parameters. A contact
with two vectors and two scalars can also have a coefficient in the
elementary model that needs to change in this continuation. Matching
changes only a working copy. An external photon contributes its polarization
spinors. An exchanged photon can instead end on a fermion pair or a
charged massive-vector pair. In the latter case the spin sum includes
momentum insertions as well as products of angle and square brackets.
The two internal helicities describe one exchange and have to be combined
before adding its contact.

A useful second example is the gluon self-interaction. The two spinor
ends previously supplied by a quark pair can instead come from an
external gluon, or from a smaller gluon tree. For example, write a
dyad as $|a_i\rangle[b_i|$ with its scalar coefficient kept separately.
The cyclic cubic contraction contains
$$
\sum_{(i,j,k)\,\mathrm{cyclic}}
\langle a_i a_j\rangle[b_i b_j]\,
\langle a_k|(P_i-P_j)|b_k] .
$$
The model supplies its coupling and antisymmetric color factor. Leaving
one slot open gives the spinor expression that attaches to the next cubic.
For two adjacent cubics there is also a local difference between the two
crossed spinor pairings. For a minimal conjugate pair of adjoint cubics the antisymmetric
difference has weight $-2$ in our normalization. In the earlier matching
procedure we determined the same coefficient from the complete four-gluon
amplitude using independent color projections.
Every higher-point tree uses that same coefficient. An external gluon's
reference must be consistent across all the terms in its amplitude.
This treatment includes the color interference and introduces no spinor
for an off-shell momentum.

A gluon propagator can appear in an individual tree even when its residue
vanishes in the sum. For example, on the $+++|---$ cut either helicity of
the internal gluon requires a zero four-gluon amplitude. Evaluating a large
sum divided by a small invariant in this channel can cost many digits.

For minimal massless adjoint interactions, direct sewing uses a common
spinor for each helicity. Take $a_i=\langle q i\rangle$ on a positive
helicity branch. The Schouten identity gives
$$
\sum_{r=i}^{j-1}\frac{\langle r\,r{+}1\rangle}{a_r a_{r+1}}
=\frac{\langle i j\rangle}{a_i a_j}.
$$
In the ordered current this exposes
$-\sum_{i<j}\langle i j\rangle[i j]=P^2$.
Cancel that factor analytically on each branch with equal helicities.
When both sides supply it, one $P^2$ remains in the numerator. The cubic
and local contributions are combined before forming the final spin sum.
For a pure gluon amplitude with two helicities of one sign, the
Parke-Taylor formula in a Del Duca, Dixon and Maltoni color basis
cancels the bracket joining those two legs directly.

One massive fundamental line can also radiate a branch of this kind.
If all the gluons have positive helicity, the numerator with external
normalizations stripped off is $F(q)=\mathcal A\prod_i\langle q i\rangle$.
At $|q\rangle=|k\rangle$ both sides vanish. Differentiate once in the
direction $p_s|k]$ of a massive emitter $s$ and cancel the common zero.
Negative helicities use the conjugate identity. This step needs the
matched gauge interaction and both emission helicities on every flavor
on the line. Other interactions retain the ordinary sewing procedure.
The explicit tree path remains available for signed comparisons.
These cancellations remove redundant denominators. Physical collinear
limits and small color components can still require higher precision.

The implementation in `sewing_blocks.cpp` constructs a candidate with these
fixed coefficients. It reads no five- or six-point expressions during this
step. With ordinary model files the constructor generates channel products for
validation. Starting at six legs, if the earlier sewing attempts leave
an incomplete result with at least two color-singlet massive vectors or
an external massless adjoint vector,
the constructor can try this candidate before fitting the parent residues.
A successful reconstruction is marked `FourPointMatchedSewing`.
The existing checks and the requested pole preference still apply.

Run this experiment from the repository root with the native test build.

```sh
build=tests/results/native-reduce-build
cmake -S csource -B "$build" -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=ON
cmake --build "$build" --target test_four_point_sewing
"$build/test_four_point_sewing" .
"$build/test_four_point_sewing" . --validate W+ W- h h h h h
"$build/test_four_point_sewing" . --catalog
```

The seven-point example builds the candidate first. Its 21 two-leg
cuts need a three-point times a six-point amplitude and its 35 three-leg
cuts need a four-point times a five-point amplitude. The test supplies the
two required six-point amplitudes by the same sewing procedure after
construction. These 56 residue checks test consistency. The 100,000 signed
Feynman comparisons test the result independently.

The optional catalog scan compares **direct sewing alone** with every
stored five-point SM row on exact external samples, with independent color
projections. It exits unsuccessfully if any comparison remains open.
The electroweak matching alone passed 1,260 of the 1,418 stored rows.
After including the gluon self-interaction, all 1,418 passed, including
all 458 rows with external gluons. The driver also checks the four
vanishing five-gluon helicity classes omitted from the model. Two give
the literal zero, and the other two cancel at the sampled kinematics.
These are sampled results. They do not establish closure at arbitrary
multiplicity or replace the independent validation of a completed amplitude.

#### Completing the sewn amplitude

When the sewn expression still misses a
residue, it can fit corrections from its exchange terms and the model's lower
amplitudes. For example, in `e,E,Z,h,h` HEPCAT can use one coefficient
for the sum of exchange trees containing the same lower contact interaction.
All spin and color components share the fitted coefficients.

A term local in a lower four-vector amplitude can still contribute to
poles of a larger amplitude. For instance, in `b,B,Z,W-,t,B` it contributes
when a fermion pair is on a neutral or charged vector pole. If the usual
sewing leaves residues unmatched, HEPCAT can remove just the line between
two minimal color-singlet three-vector interactions. It pairs the four
remaining angle and square spinors in the three possible ways, keeping the
other propagators, spin sums, color tensors and fermion signs. The signed
residues of the larger amplitude fix the correction. The report marks a
successful fit with `+VectorContact+ResidueCompletion`. This step uses the
constructive models alone.

There is also a useful exact zero at five points and above. If all external
particles are massless, all lower factorization products are absent, and
there is no independent local contact, locality leaves only a polynomial
in the external spinors. Such a polynomial has nonnegative degree under a
common rescaling of the momenta. A strictly negative high-energy bound
therefore fixes the amplitude to zero. One example is the tree amplitude
with five gluons and one negative helicity.
For massive five-point vector amplitudes, a complete lower amplitude can
already contain several trees in the sewn sum. HEPCAT keeps the pole list
of each elementary tree so it can combine complete lower products on the
chosen channels with only the complementary trees. Its local numerator
fit then uses the remaining signed residues. This is recorded as
`+LocalSinglePoleNumerators`.
If a physical channel still fails at the renormalizable energy bound, HEPCAT
can send the sewn expression and its lower-point residues to factorization
completion. For four gluons it can solve separately for each independent
color tensor. The report records this as `+PoleProjection`. This step
requires the model to have no independent contact vertex for these legs.
When the poles agree but fixed-angle high-energy behavior fails, the native
constructor can fit a local contact term for that same sewn expression.
The factorization report records these steps as `+ResidueCompletion` and
`+ContactCompletion`. The returned expression must pass final
validation, including a signed comparison when a Feynman model is attached.
Use `amp.last_construction().final_method` and `amp.last_factorization().route`
to see what succeeded. The construction report records the numbers of sewn
block products and elementary trees. Automatic construction can try sewing
when an eligible reconstruction remains unresolved. See the paired
[SM sewing comparison](../tests/SM-6-point/README.md) for construction time,
peak memory, and independent checks on the same signed amplitudes.

### Run the five-point Standard Model example in C++

For a massive color-singlet Dirac pair radiating four through seven massless
vectors of one species, automatic construction checks the model's topology
and minimal cubic couplings. With equal helicities it returns the second-order
Dirac line and its Bose summand. With both helicities it combines subset
currents from the two ends of the line. The report identifies these routes
as `EqualHelicityDiracLine` and `MixedHelicityDiracLine`. The pole preference
selects the polarization references and the ordinary validation checks apply.
Forcing either ordinary or ordered reconstruction selects the corresponding
on-shell algorithm. A stored amplitude can be used for a signed comparison.

Call `amp.construct()` to let HEPCAT choose. For example, it starts with ordered
residues for four massive vectors and a scalar, and with ordinary completion
for five scalars. The choice uses the external spins, masses, repeated fermion
species and pole preference. It requires no construction or timing trial.
For five through seven legs with only massive color-singlet fermions and
massless vectors, physical references favor ordered reconstruction when two
or more vectors radiate. With a single vector and two fermion pairs at five
points, ordinary completion usually produces a smaller physical expression.
With cyclic references the measured six-point case with two fermion pairs
and two massless vectors also starts with ordered reconstruction.
In the five-point SM driver the corresponding option is `--method auto`.

At six points the automatic constructor can learn the pole-free part of a lower
amplitude. It subtracts the sum of its ordinary constructive sewings from the
stored lower amplitude, fits the difference in external spinor brackets and
momentum insertions, and checks the fit at fresh kinematics and model parameters.
The next multiplicity sews the resulting polynomials. It fixes the final local
term from the fixed-angle energy bound and checks the signed residues on every
original channel. This path currently applies to color-singlet massive
scalars and vectors. Three external vectors give a small enough basis to try
first. A fit that exhausts its basis leaves the ordinary alternatives available.

To force one method, pass `--method ordinary` or `--method ordered`. In C++:

```cpp
hepcat::construct_options options;
options.method = hepcat::reconstruction_method::ordered; // or ordinary
amp.construct(options);
const auto& report = amp.last_construction();
```

The report records the first and final methods, the reason for the initial
choice and, if both were tried, the reason for the second attempt. A forced
method reports its own failure. In automatic mode an unresolved constructive
fit can try the other eligible method. Independent validations take place
after selecting the candidate. The older `--ordered-residues` flag and
`ordered_transverse_reconstruction = true` still force ordered reconstruction.

A fit at fixed masses can exchange a fermion mass in the numerator for
additional momentum insertions divided by that mass. This can cause large
cancellations for light fermions. After excluding forbidden poles, the
ordered method prefers a form without explicit inverse external fermion
masses, then compares the remaining forms by pole preference and complexity. For a five-point fermion
pair with massive vector polarizations and no massless vectors, it can
retry the fit keeping each vector's angle and square spinors together.
It checks the new expression on independent cuts and model parameter
assignments before accepting it. The masses in physical propagators are
unchanged. See [the ZZh example](../tests/SM-5-point/README.md#construct-and-validate-in-c).

The ordered method requires a vanishing boundary at large complex momentum
under an all-line transverse shift. A vertex model can declare this physical
input for a given multiplicity by writing, for example, `VanishingTransverseBoundary 5`
above the first column header in its amplitudes file. The SM vertex model
supplies this declaration for five legs and the elementary QED model for five,
six and seven legs. A forced ordered call supplies the
assumption for that process directly. Automatic mode uses ordinary construction
for undeclared multiplicities, independent elementary contacts, explicit
correction inputs and unsupported reference policies. Eight and nine legs
retain the ordinary default pending direct comparisons.

For a fully massive process with a known vanishing transverse
boundary, `ordered_shift_evaluator` evaluates the signed amplitude directly
from its lower-point channel products. It freezes those products and the model
parameters once. Give each call a conserved on-shell phase-space point, with
the same coherent spin state on its angle and square spinors. The return value
is a complex amplitude for those external states. A second direction and a
second reference choice provide independent consistency checks. This numerical
interface also accepts complex on-shell momentum matrices via
`transverse_spin_point`. For example, given an existing `amplitude process`
and a `validation::point p`:

```cpp
hepcat::ordered_shift_evaluator evaluate(process);
const auto signed_amplitude = evaluate(p, 581);
```

Each quadratic channel pole contributes the value at zero of the linear
interpolant of its sewn numerator at the two roots, divided by the original
propagator. The zero-boundary assumption is supplied by the caller. Checking
different directions cannot establish a missing local contact term. The
six-point test runner `hepcat-sm-six-transverse` freezes predictions before
computing a separate signed Feynman reference. Its output retains raw
discrepancies when an independent high-precision reference replay is needed.

For a helicity component that loses digits through cancellations, use
`precise_ordered_shift_evaluator` from the same header. Its `masses()` supplies
the high-precision masses to `validation::precision::reconstruct`. Pass the
resulting phase point, one pair of coherent spin coefficients per leg, and
the direction seed to the evaluator. The 160-bit replay recomputes the model
couplings, shift roots and signed lower amplitudes before combining the cuts.

To obtain an ordinary symbolic `amp_expression` for the same boundary assumption,
include [transverse_expression.hpp](transverse_expression.hpp). First generate the
signed lower-point products. Then request the transverse expression explicitly.

```cpp
process.generate_factorization_products(2);
hepcat::transverse_expression_options options;
options.vanishing_boundary = true;
auto trial = hepcat::reconstruct_transverse_expression(process, vertices, options);
```

This experimental representation accepts five to twelve massive scalar, fermion
or vector legs, including at least two nonscalar legs. A scalar shift borrows an
external spinor. Color tensors remain exact in the symbolic expression. The
numerical evaluator contracts them coherently for the supplied external colors. The routine reduces each cut numerator modulo its shifted
propagator and sums the constant remainders divided by the physical propagators.
Its algebraic divisions can introduce removable denominators depending on the
external spin states. Evaluate the result on generic coherent spins and check
precision when these denominators nearly vanish. The returned expression shares
repeated subexpressions. Inspect `trial.unique_nodes` and `trial.expanded_nodes`
before printing it. If a size bound is reached or a regular shift cannot be
witnessed, `trial.expression` is empty and `trial.detail` gives the reason.
The witness checks the division denominators. Signed amplitude validation and
establishing the physical boundary condition are separate checks.

The ordered construction from lower-point amplitudes follows Chen, Liu and Mahbub.
It starts with zero. On each physical cut it fits the signed difference between the sewn
lower-point product and the current residue. The correction can use the current propagator
and later propagators. In a spinor representation, radiation from different legs can
produce overlapping physical denominators. The code also tries linear combinations of
terms already present in the sewn products. Each accepted update must preserve every
earlier residue.
When both sides of a cut have at least three external legs, HEPCAT can also retain
an entire sewn product as one candidate numerator divided by its poles. This
keeps a factored lower-point amplitude intact when expanding its spinor terms
would exhaust the search budget. Only products with physical poles and negative
transverse-shift degree enter this fit. All cuts still constrain the coefficients,
including cuts whose own products did not qualify.
For color-singlet processes with external massless vectors, the constructor can
also sew compatible sets of cubic cuts from the vertex model. Applying the
equal-mass emission identity before summing internal spins preserves numerator
terms that can be lost when a single cut is continued on its own. All terms
for the same external vector share a reference spinor. Grouping the terms by
their earliest physical cut lets the signed lower-point residues fix their
coefficients without disturbing earlier cuts. HEPCAT then chooses external
momenta for the references and checks every pole and the large-shift boundary.
With cyclic references, it also checks the alternative expression against this
physical-pole form and tests cancellation on its additional poles. The search
has a finite topology budget and can report an unresolved reconstruction.

A sewn numerator can contain a factor that cancels a propagator. The ordered method
tries low-degree spinor numerators on the remaining poles separately so these terms
can still be found when the larger search exceeds its budget. If one momentum
insertion is insufficient, it tries two. For a massive fermion it first searches
without explicit inverse powers of its mass, which can amplify roundoff for light
fermions. Each candidate must reproduce the original residues as the model parameters vary.
If every nonzero sewn product shares a spinor bracket that stays fixed under the shift,
the code can factor it out and fit the remaining spinor slots separately on each cut.
For wider tensor searches it also tries terms on pairs of compatible physical poles,
with up to one momentum insertion on a single pole and up to two on a pair.
The fit uses finite-field kinematics and rational model assignments, then checks the lifted
coefficients at fresh exact points. Three orderings based on the sewn products and the
channel inventory compete on final expression complexity. Equivalent orders run only once.

The shift holds both coherent massive spinors fixed. On a massless leg, it holds the angle or square spinor carrying the helicity weight fixed and shifts its partner. A massless vector can use an external spectator momentum when its normalization is a physical propagator. With massive vectors present, the first tensor search assigns one angle and one square spinor to each massive polarization before applying the spectator momentum to the massless spinor. If that search cannot complete any channel order, the unrestricted tensor basis remains available. The code checks
at an exact rational point that momentum is conserved and that the physical denominators
have distinct simple deformation roots and grow quadratically. A term with `k`
denominators can therefore contain up to `2k - 1` powers of shifted momentum in its
numerator and still vanish at infinity. This bound excludes a polynomial contact term.
Vanishing of the **target** at infinity is a physical input. The separate fixed-angle
energy check tests a different limit. No deformation roots or Feynman amplitudes
are used to determine coefficients. A supplied Feynman model enters after final reduction.

For five external legs with a radiated massless vector, a further search writes
each vector polarization with one angle endpoint and one square endpoint.
It keeps the auxiliary spinor of each massless polarization independent while
fitting the signed lower-point residues. For two external fermions it also
enumerates open spinor chains between their endpoints. Each update uses the
current pole and at most one later compatible pole. The completed sum uses a
spectator momentum whose normalization is a supplied physical propagator.
For a fermion pair, HEPCAT can fit the model mass monomials and the spinor
terms together. A spinor basis sufficient at one mass assignment can otherwise
give coefficients that fail as the independent masses vary. Independent exact
cut samples check the resulting sum and its physical-reference substitution.
When one or two null vectors can radiate from the massive vector lines and
from any external fermion pair, the ordered constructor tries this basis first.
Otherwise it remains available after the previous bases and external orderings.
The choice uses the supplied channel splits and masses.

The coefficients must work when the independent parameters of the model change.
HEPCAT samples those inputs separately and evaluates the dependent couplings at each assignment.
It also checks the proposed result on every physical cut while perturbing one input at a time.
This detects a mass polynomial that fits the sampled ratios and gives the wrong residue
when a single mass changes.

The search accepts spin zero, one-half and one, including chiral massless particles.
For colored legs it projects the entire vector of cut amplitudes onto an independent
SU(3) color basis. A zero coefficient on one cut still constrains that component.
The constructor restores the color tensors before checking the signed amplitude.
For a massless pair with a massless exchange, either chiral bracket can supply a
physical collinear pole. When the external helicities allow it, the search enumerates
single-chirality monomials by their little-group weights and mass dimension. For
radiation off a massive particle it can also use that leg as a reference when the
polarization denominator is an actual physical pole. If the numerator basis is
exhausted, the constructor can regenerate model-derived residues in another
external-leg order. It restores the original spin and color labels and checks
the signed residues and the high-energy bound in that order. User-supplied
residue products keep their stated assumptions.

The SM model files declare `Amplitudes [PreferPhysicalPoles]`. When equivalent
candidates are available, the native constructor and SM catalog prefer a
physical form up to twice the complexity of the simpler form with apparent
spurious poles. Within the same pole class they minimize complexity, then
leaf count. In automatic mode, a displayed spurious denominator can trigger a second
construction when both methods apply. The preferred candidate goes through
the same validation as a forced result.
In an ordered reconstruction with both helicities of massless vectors, the
vectors can supply one another's reference spinors. If the usual bases leave
a residue unresolved, the constructor tries this choice and checks cancellation
on independent charts before accepting the result.
For a strict calculation, set `construct_options::require_physical_poles` or
use a model headed `Amplitudes [PhysicalPolesOnly]`. To inspect a stored or proposed expression, call
`model::nonphysical_denominators(legs, expression)` on the lower-amplitude
model. The returned list is empty when all displayed pole locations pass.
Run `hepcat-sm-five-point --audit-poles` to check the four- and five-point
entries in SM model 2 without constructing amplitudes or running Monte Carlo.

The search space is finite. An unsupported residue, an independent elementary contact of the same
multiplicity, or exhaustion of the basis budget raises an error. The ordinary constructor remains available for an unresolved cut. The residue checks establish agreement at the sampled kinematics.
The target's large-shift behavior requires an independent theoretical argument.

When a five-point residue fit stalls for massive vectors and scalars with at least
three vector legs, the constructor can solve for the missing numerator at each pole.
It chooses a common external leg, preferring a scalar, and sews the complete three-
and four-point amplitudes for each two-leg channel containing that leg. Such channels
cannot appear together in a five-point tree. It keeps the remaining elementary
constructive diagrams and fits each missing residue with local spinor products over
that channel's propagator. For five vectors it also tests whether an identical-boson
exchange supplies a previously fitted numerator. The destination residue must agree
before the exchange is accepted. The fit varies the model masses and couplings
and checks the assembled amplitude on fresh exact cut samples. The construction
report calls this route `LocalSinglePoleNumerators`.

For two fermions and three massive vector bosons, the constructor can expand
each missing pole numerator in products of the external vector spinors.
Signed residues from the lower-point model determine their coefficients.
With a massless fermion it tries this form early to avoid cancellations from
shift denominators. With all external legs massive it tests the prepared
diagram sum first. A local solution must also admit high-energy completion.

When supplying a color coefficient with `add_prepared_factorization_product`,
pass the prepared lower product and its discarded remainder. HEPCAT applies
the sewing sign when it forms the target residue. When working directly with
the target residue, that sign is already included.

For four fermions and a massive boson the constructor can choose three legs and
use the lower amplitudes on all three pairs among them. Every pair intersects
the other two, so a constructive tree can contain at most one of these channels.
This gives a second way to fix double residues when two weak-current pairings
are present. Single-pole numerators carry the external spin degrees, including
the specified chirality of each massless fermion. The fit orders its spin tensors
by spin, color representation and masslessness, so reordering the external
particles retains their labels and fermionic signs. Colored processes use this
construction on each independent color coefficient. When a lower product contains
a spinor denominator, the constructor can fit local numerators over compatible
pairs of physical poles. It fixes one residue at a time, then checks all residues
together on independent masses, momenta and spins before high-energy completion.
The dimensional fit includes masses that enter only through model couplings.
After the existing diagram and lower-channel fits have been tried, a local
candidate can bypass the expanded search when the ordinary high-energy
completion succeeds on a temporary copy. This includes cases that need a
regular contact term. The separate factorization function returns the pole
expression before that contact term is added.

For four fermions and one radiated massless vector, a further fallback first
matches the exchange cuts. It reads the emission denominators from the actual
channels. It tries spinor products on a single emission pole and a chain with
the radiated leg at both ends on the common emission denominator. If these
tensors cannot fit a cut, the wider numerator basis is available. The remaining
emission cuts can share the radiated leg. The final candidate must agree on
every cut, including held-out parameter assignments. An explicit request to
keep independent reference spinors retains its original behavior.

At four points this recovery also applies to four massive vectors or a fermion
pair and two massive vectors. If the original pole sum requires a high-energy
correction outside the available contact basis, the constructor reconstructs
its single-pole numerators directly from the three-point amplitudes. For colored
fermions it fits the signed residues separately in each independent color tensor.
It restores those tensors and repeats the high-energy check on the full result.
Explicit high-energy input expressions retain their prescribed continuation.

The [five-point driver](../tests/SM-5-point-construction.cpp) uses model 1 for elementary interactions and model 2 for complete four-point subamplitudes. It enumerates the external states allowed by the model and checks the notebook inventory before calculating. `hepcat-sm-five-point --family eebarAhh` constructs both photon helicities of electron-positron annihilation into a photon and two Higgs bosons. Each helicity has seven residue checks. The driver checks signed amplitudes against Feynman diagrams and exports both helicities together for CalcHEP and MadGraph comparisons. The [five-point inventory](../tests/SM-5-point/README.md) gives the sector filters and output paths.

## Generate from HEPCAT model files

A native program can start with particle names. Read each model once and reuse it across processes. The QED vertex model is number 3. Use model 4 for physical poles or model 5 for expressions that allow spurious poles. A catalog row marked `PendingConstructiveDerivation` is unavailable for lookup and sewing. See the [reconstruction record](../tests/benchmarks/publication-qed/constructive-reconstruction.md) for the checked rows. Use models 1 and 2 for the corresponding SM pair.

To read a catalog entry directly, supply the ordered all-incoming particle names, including photon helicities:

```cpp
hepcat::model catalog("models", 4);
auto amp = catalog.retrieve_amplitude({"e", "E", "A.+", "A.-"});
std::cout << amp.plain_text() << '\n';
```

The result owns its expression and external masses. It includes the stored factor and uses the requested leg numbering. Repeated species keep their occurrence order. An absent row gives the zero amplitude with the requested external masses. A complete model only needs to list its nonzero amplitudes. Exact row order takes priority over multiset matching. An ambiguous match or a Feynman model throws `std::invalid_argument`.

The amplitude column uses angle and square brackets. For example, `[13]<24>` is the product of two brackets. In `<1,(2+3),4]`, the insertion is the sum of momenta 2 and 3. The particle table identifies the ordinary massive and massless spinors. A marked endpoint such as `p3` in `<p3,1>` is a polarization spinor that still needs its photon reference choice.

For a calculation at a fixed multiplicity, `model(directory, number, scope, maximum_multiplicity)` reads only vertices and amplitudes through that number of external legs. The particle and parameter definitions retain their original scope. The QED catalog runner uses the largest selected process as its limit. Looking up a larger process in a bounded model reports the cutoff. The three-argument constructor reads the complete table.

A large model may split a multiplicity across several files. For example, `AmplitudeParts 6 3 1200` in the header of `amps2.mdl` declares 1,200 six-point rows divided among `amps2.6.1.mdl`, `amps2.6.2.mdl` and `amps2.6.3.mdl`. Keep all parts beside the main table. Each part uses the same row format, parameter scope and final `======` separator. The reader checks the multiplicity and total row count. A model limited to five points skips these files entirely.

The table syntax is `LegOrbit[groups;projections;common;formula]`. The last field is the spinor formula to sum. For example, `-1.3,+5.6` antisymmetrizes legs 1 and 3 and symmetrizes legs 5 and 6. The reader permutes the external labels, applies the listed substitutions to marked polarization endpoints, and multiplies the sum by the common factor. The rule `A5=6` takes the angle endpoint of photon 5 from leg 6. The rule `A5=5@1` uses the square spinor of leg 5 contracted with momentum 1. A dash denotes an empty group or substitution list.

```cpp
#include "hepcat.hpp"

hepcat::model vertices("models", 3);
hepcat::model lower_amplitudes("models", 4);
hepcat::amplitude amp({"e", "E", "A.+", "A.+", "A.-"}, vertices, lower_amplitudes);
amp.generate();

const auto& diagrams = amp.diagrams();                       // 6 reduced diagrams
const auto& channels = amp.factorization_products();          // 6 reduced products
const auto& factorized = amp.complete_factorization();
const auto& final_amp = amp.complete_high_energy();
```

The reader loads the particle, variable, function and interaction tables for the selected number. Model copies share those immutable tables. The two models can come from different directories if their common external particle definitions and parameter scopes agree. A separate model can be used at the same time without creating global parameter names.

`generate_diagrams()` and `generate_factorization_products()` are available separately. Calling `generate()` schedules both collections in one queue. A single worker sews the complete internal spin or helicity sum for its row and reduces that row with its own numerator shells. It keeps the reduced result and off-cut remainder and releases its working algebra. Output order is independent of worker completion order. Subsequent generation calls skip collections already built. Pass a worker limit, such as `amp.generate(4)`, or use `amp.generate(1)` for serial execution.

Automatic constructive references use a cycle of massless external particles when available and a massive spectator for a lone photon. Pass `hepcat::generation_references::keep` to keep explicit references or `hepcat::generation_references::physical` to request physical denominators where a suitable spectator exists. For a bare three-point vertex with a massless vector and an equal-mass pair, both momentum references are singular. The native generator retains the model's cubic x or x-tilde factor in that case. A factorization product is defined on its own pole. Its continuation can differ from the Mathematica representative while giving the same residue.

For `e,E,A.+,A.+` and its negative-helicity partner, choose `generation_references::physical` for end-to-end completion. A four-point determinant identity removes the extra momentum insertions on each numerator's own shell. Both helicities then give a single term with two physical propagators and pass the high-energy check. The automatic cyclic choice for the positive-helicity pair still leaves its high-energy correction unresolved.

From Mathematica, after loading HEPCAT and the optional bridge, the equivalent call is

```wolfram
batch = HEPCATNative`GenerateNativeAmplitude[{"e","E","A.+","A.+","A.-"},
  ExpandFileName["models"], 3, 4, binary];
batch["Diagrams"]
batch["FactorizationProducts"]
```

For an independent Feynman diagram calculation, give the one-model constructor a CalcHEP model directory containing `lgrngN.mdl` and call `generate_diagrams()`. The result contains the raw Dirac and Lorentz tensors with off-shell internal propagators and only external mass rules. The four-argument Mathematica bridge call `GenerateNativeAmplitude[process, directory, number, binary]` returns those rows for use with the package's `FeynmanToSpinorProducts`. Native spinor reduction applies to constructive input.

In the Mathematica bridge, `"PolePreference" -> "AllSpurious"` requests the cyclic massless reference policy with the massive-spectator fallback.

The [generation benchmark](generation_benchmark.wls) compares individual diagram spin polynomials, including their remainders, at two conserved exact points. It compares each factorization product at two regular points on its own pole. It times the fused native generation and reduction separately from model loading and bridge transfer. Run it with a licensed Wolfram kernel after building the executable. The [model reader check](model_reader_oracle.wls) compares vertex expressions and factors with Mathematica for all shipped constructive and CalcHEP models. Additional checks cover [three identical fermion pairs](generation_six_fermion_checks.wls), [quark color coefficients](generation_color_checks.wls), [gluon channels](generation_gluon_checks.wls) and [off-shell Feynman tensors](generation_feynman_checks.wls).

On the eight-worker release build, the electron pair with four positive-helicity photons took 1.02 s with one worker and 0.32 s with eight for its 24 diagrams and 14 channels. Peak RSS went from 5.7 to 12.1 MiB. For four W bosons the corresponding times were 8.03 s and 2.51 s, with 15.1 and 37.3 MiB peak RSS. These timings cover topology generation, sewing and reduction after loading the models. The [measurements for all eight processes](generation-benchmark-results.json) also report model read time and Wolfram raw generation time separately.

## Validate the final amplitude

Give the process its elementary model, lower-point amplitude model and, optionally, a separate CalcHEP model. Here the first two external legs are the incoming electron and positron. The stored analytic expression uses all momenta incoming.

```cpp
#include "hepcat.hpp"
#include <iostream>

int main() {
    hepcat::model vertices("models", 3), channels("models", 4);
    hepcat::model rules("tests/reference-models/calchep", 2);
    hepcat::amplitude amp({"e", "E", "A.+", "A.+"}, vertices, channels, rules,
                          hepcat::generation_references::physical);
    amp.generate();
    amp.complete_high_energy();  // Includes factorization and final external-only reduction.
    auto report = amp.validate();
    std::cout << "Validation seed " << report.seed << '\n';
    for (const auto& check : report.checks)
        std::cout << check.kind << " " << check.label << ": " << check.detail << '\n';
    for (const auto& check : report.numerical)
        std::cout << check.kind << ": " << check.compared << " points, " << check.failures
                  << " mismatches, max relative error " << check.max_relative_error
                  << " " << check.detail << '\n';
    if (!report.passed()) return 1;
    std::cout << amp.final_amplitude().str() << '\n';
}
```

`generate()` schedules the independent Feynman diagrams alongside the constructive work. `amp.feynman_diagrams()` returns the raw tensors. To attach the model to an existing process, call `amp.set_feynman_model(rules)`. Each Feynman tree uses off-shell internal momenta. Its Dirac and Lorentz contractions are performed once per validation before the numerical loop. In the optional Mathematica bridge, pass `"FeynmanModel" -> {directory, number}` to `GenerateNativeAmplitude` and inspect `batch["FeynmanDiagrams"]`.

Physical residues use the signed lower-point products on their cuts. The checker searches the expression for other kinematic denominators and tests their cancellation. Fixed-angle checks examine the powers of energy above the bound. These checks run on dedicated kinematic charts. The separate numerical sweep draws **10,000 distinct conserved scattering points by default**, with two incoming particles, the model masses, fixed specified helicities and sampled coherent massive-spin states. Colored numerical amplitudes share the same external colors. A remaining reference spinor is varied with momenta and spin states held fixed. When the final reduction changes the expression, the sweep also compares its values before and after reduction. A sweep with only a finiteness check is identified as `FiniteAmplitude`.

Use `amp.validate(candidate, options)` to check a proposed result directly. This overload accepts a mass-tagged `amp_expression`. It leaves the completion result available. Options include `points` (at least 10,000), `workers`, `seed`, `relative_tolerance` and `absolute_tolerance`. Both models evaluate their numerical parameters from their own files. Use `options.parameters["Me"]` for a common override or the complete scoped name for a model-specific one. The residue and energy charts use exact parameter assignments, independently configurable through `exact_parameter_points`. Both tolerances apply to the complex amplitude itself. The defaults are relative tolerance `1e-8` and absolute tolerance zero. Every out-of-tolerance comparison is repeated using 160-bit GMP arithmetic. The replay regenerates the physical momenta, spins and references from the original random draws, resolves supported model relations at that precision and reevaluates the signed difference. This matters near cancellations where rounding the external kinematics alone can exceed the comparison tolerance. The report keeps both sets of maxima, the replay count, the first raw outlier seed and the first unresolved or confirmed failure seed. The separate `samples_per_cut` and `energy_directions` options control the dedicated charts. A mismatch, unsupported operation or incomplete point count prevents a passing report. Real scattering samples require four or more external legs.

The independent comparison matters for contact interactions. For example, adding a constant to the four-Higgs result preserves its residues and allowed high-energy power. The Feynman comparison detects the shift. For external quarks, antiquarks and gluons the dedicated checks project the SU(3) tensor onto scalar components. Exact contractions in a rescaled Gell-Mann basis preserve vanishing external color components in the numerical comparison. An exact check outside the supported color basis reports `unresolved`. Raw Feynman diagrams use the tree-level propagators with zero widths.

The mixed five-point QED, four-W and ZZWW end-to-end tests carry the CTest label `integration`. Run `ctest -L integration -V` in the build directory to see the pre- and post-reduction expression sizes, numerical errors and replay counts. The [Wolfram comparison](validation_feynman_bridge.wls) checks the signed conversion of individual native Feynman diagrams, including four-gluon and four-W diagrams.

## Reduce diagrams and factorization products in one batch

Use `hepcat::amplitude` when several items have the same ordered external masses. Add the diagrams and the sewn factorization products before calling `reduce()`. Each diagram can have several internal numerator shells. Each factorization product has its own channel shell. A product stores the complete HEPCAT channel expression, including its original denominator. Duplicate rows and their individual exchanged masses keep their positions.

```cpp
#include "hepcat.hpp"

hepcat::amplitude amp({"me", "me", "0", "0"});
amp.add_diagram("MomProd[1,3]", {{{1,3}, "me"}});
amp.add_factorization_product("MomProd[2,4]", {{2,4}, "me"});
amp.reduce();

const auto& diagram = amp.diagrams().front();
const auto& product = amp.factorization_products().front();
auto rest = diagram.expression.discarded_remainder();
```

In this small example both dot products reduce to zero. Adding the corresponding stored remainder recovers each input away from its cut. The two collections keep their original order when threads finish at different times. A successful call updates all pending items together. If one fails, the earlier visible expressions and remainders remain available. Adding an item after a successful call and calling `reduce()` again schedules just the new work.

The combined queue starts larger input expressions first. The default worker count is the smaller of the number of pending items and the hardware thread count (at least one for a nonempty queue). `amp.reduce(1)` runs serially. Use a positive limit such as `amp.reduce(4)` when the intermediates are large relative to available memory. `last_worker_count()` reports the size of the dispatch team, including the caller.

### Use the batch from Mathematica

Build the native code with the commands below. From a kernel whose working directory is the repository root, evaluate

```wolfram
Get["csource/NativeAmplitude.wl"]
```

Then evaluate

```wolfram
qed = ReadModel["models", 3];
qedFactorization = ReadModel["models", 4];
binary = ExpandFileName["tests/results/native-reduce-build/hepcat-reduce-amplitude"];
batch = ReduceNativeAmplitude[{"e", "E", "A.+", "A.+", "A.-"},
  qed, qedFactorization, binary];
batch["Diagrams"]
batch["FactorizationProducts"]
```

The bridge loads HEPCAT if needed, generates both lists in Mathematica, and sends them to a single native amplitude. To reuse already generated rows, call `ReduceNativeAmplitude[diagramPairs, channelRows, binary]`. Mathematica contracts spin indices and resolves each row's explicit mass labels before transfer. By default, the batch keeps the reference spinors of its input. With at least two massless external legs, `"PolePreference" -> "Cyclic"` requests a common cyclic reference choice across the batch. `"Workers" -> 1` requests serial native reduction.

The returned lists have the ordinary HEPCAT diagram and channel formats. `"DiagramRemainders"` and `"FactorizationRemainders"` hold the off-cut corrections in the same order, with zero for an empty remainder. A factorization product containing a cut-only object such as a massless exchanged-particle x factor has a physical interpretation on that pole. Its reduced form and remainder preserve the supplied symbolic continuation. Save the batch if a later step needs those corrections. Passing just the two lists to `CompleteFactorization` supplies the reduced rows only. `"ReductionSeconds"` measures the native `amp.reduce()` call. Wrap the Mathematica call in `AbsoluteTiming` to include generation, transfer and result reconstruction. This optional entry point can be called independently of `ConstructAmplitude`.

### Combined queue benchmark

These timings use the actual QED diagram and factorization rows on an Apple M3 with eight hardware threads. Each table entry is a median in milliseconds over seven interleaved runs after warmup. The two-queue timing adds the native time to reduce the diagrams in parallel and then the products in parallel. The combined queue uses the same reductions and worker limit. The caller columns time the complete Mathematica calls on pre-generated inputs, including conversion, process startup and reconstruction of the result.

| Electron pair plus photons | Diagrams + products | Serial native | Two parallel queues, native | Combined queue, native | Two calls, caller | Combined call, caller |
|---|---:|---:|---:|---:|---:|---:|
| Two, ++ | 2 + 2 | 0.71 | 0.78 | 0.80 | 41.7 | 25.9 |
| Three, ++− | 6 + 6 | 24.43 | 13.16 | 9.76 | 111.2 | 90.1 |
| Four, ++++ | 24 + 14 | 129.49 | 45.28 | 41.95 | 313.7 | 298.8 |

All three schedules returned identical ordered expressions, metadata and remainders. Mathematica independently checked every spin coefficient of each input against its reduction plus its remainder at four exact off-cut samples. Each of the 22 factorization products also retained its nonzero residue at a regular point on its own pole. Adding a term that vanishes on a chosen shell to a real diagram and to a different channel exercised nonzero remainders in each collection. See the [sample timings and validation counts](batch-benchmark-results.json).

A separate SM check used the six WWWW diagrams from model 1 and six factorization products from model 2. Serial and eight-worker reductions agreed item by item. The full spin polynomials of all six diagrams and four massive-exchange products agreed at an exact conserved point after restoring remainders. One diagram had a nonzero remainder. All six products preserved their nonzero residues on their respective poles, including the two photon-exchange products with cut-dependent x factors.

To reproduce the combined benchmark from the repository root, set `HEPCAT_BATCH_BINARY` to the absolute path of the built `hepcat-reduce-amplitude` executable and run `WolframKernel -script csource/batch_benchmark.wls`. This also writes its compact report under `tests/results/native-batch-benchmark`. With the same environment setting, run the focused bridge regressions using `WolframKernel -script csource/batch_bridge_tests.wls`.

## Complete the physical factorization channels

Once the process contains its diagrams and **all** its sewn channel rows, call
`amp.complete_factorization()`. The return value is a reference to the completed
`amp_expression` owned by the process. Copy it to keep it across later mutations
of the process. An explicit worker count of one runs the completion serially.

```cpp
#include "hepcat.hpp"
#include <iostream>

int main() {
    hepcat::amplitude amp({"me", "me", "0", "0"});
    amp.add_diagram("g");  // Contact contribution already in the input.
    amp.add_factorization_product(
        "Times[-1,Power[PropDen[Mom[Multiparticle[1,3]],me],-1]]",
        {{1, 3}, "me"});
    const auto& completed = amp.complete_factorization();
    std::cout << completed.str() << '\n';
    std::cout << amp.last_factorization().route << '\n';
}
```

This example restores the missing exchange and keeps the supplied contact
contribution, giving $g+1/((p_1+p_3)^2-m_e^2)$. Supply the full channel
expression in HEPCAT sewing conventions. The solver removes the integration
contour factor when present and applies the sewing sign once. It groups a cut
and its complement at the same exchanged mass and sums their supplied state
contributions. For data prepared elsewhere, `add_prepared_diagram` and
`add_prepared_factorization_product` accept the reduced expression, shell
metadata, and its discarded remainder. Ordinary additions are prepared on
demand.

On each cut the target residue minus the seed residue is the right-hand side
of an equation. The columns are residues of possible corrections. Every cut
constrains the same coefficients. The solver starts with the seed and tries a
common rescaling of its pole terms, retained remainders, and individual diagram
or channel contributions. It can also change a polarization reference or shift
two distinct massless legs to continue a sewn numerator off its original cut.
For external states with a massless leg and a massive leg, the solver can also try a deformation transverse to both momenta. It builds the shift direction from the massless spinor and the massive momentum. The massive spinors transform with their little-group indices intact. Each trial includes every moving nonzero residue and is checked on all the original physical cuts, including stationary ones. Of the passing trials the solver prefers the lowest reduced complexity, breaking ties by expression size. If a candidate matches the physical residues but retains a pole after the physical denominators have been cleared on a conserved chart, the solver tries alternative continuations. A replacement must pass both the residue and locality checks. The independent signed Feynman comparison takes place after construction.

If independent scalar assignments prevent a five-point or higher residue fit, the solver can also sample the relations declared in the vertex and factorization models. It fits the existing constructive channel directions on three exact parameter assignments and checks the signed residue coefficients on three further assignments with fresh momenta and spins. The expression retains its symbolic couplings and masses.

When a high-energy correction is required, local spin tensors can take a scalar coefficient directly from the candidate if its mass dimension is correct. Dimensions come from the particle masses declared in the model, including particles absent from the external state. With automatic model sampling, contact coefficients are fitted at six parameter assignments and tested at three further assignments. Explicit parameter choices remain available through `high_energy_options`.


For massless adjoint vectors the solver can test cyclic bracket denominators. A bracket cycle has degree two on each leg. When the little-group weights and tree energy dimension fix a unique chiral numerator, the remaining unknowns are the coefficients of the cyclic orderings. The solver fits these coefficients separately for every independent color tensor using the model's signed lower-point products. For five gluons, choosing structure-constant chains with legs 1 and 5 at opposite ends pairs the color tensors with the spinor orderings. Each of the six independent color coefficients then needs just one term for either chirality.

A separate case occurs when all external states are massless and every sewn residue vanishes. A local contact polynomial has nonnegative energy degree. If the requested energy bound is negative, these conditions fix the amplitude to zero, provided no independent contact input was supplied.

Workers assemble exact rational rows independently on different cuts. One
sparse elimination determines the shared coefficients, then fresh cut points
test the resulting expression. A failed validation point supplies another
constraint. The fit uses external momenta obeying momentum conservation,
the external mass shells and the selected channel shell. It varies kinematics,
spin and model parameter values. Internal numerator-shell assumptions from
unrelated diagrams are excluded from this check.

The returned expression has passed sampled **physical residues**. A term
regular on every physical cut can still change an off-cut amplitude, including
through spurious denominators. Follow with `CheckAmplitudes` for the spurious
poles, external references, high-energy behavior and an independent Feynman
comparison. A missing direction, unsupported input, or unsampleable cut
produces an error and publishes no new completion. Supply additional full
amplitude directions with `factorization_options::correction_basis` if
needed. The current native evaluator handles simple physical poles and a
bounded spinor/scalar dialect, with coefficients in the rationals extended
by $i$ and $\sqrt{2}$. Reduce color tensors to independent coefficients before
using this method. Sampled scalar parameters are independent unless their
algebraic relations have already been substituted in the input.

In Mathematica the optional bridge accepts the previous batch directly.

```wolfram
fit = HEPCATNative`CompleteNativeFactorization[batch, binary, "ReturnDetails" -> True];
fit["Amplitude"]
KeyTake[fit, {"Route", "Channels", "Rank", "ValidationSamples", "CompletionSeconds"}]
```

Without `"ReturnDetails" -> True` the result is simply `{externalMassRules, expression}`.
You can also supply two detailed `PrepareAmplitudes` reports, raw diagram and
channel lists, or a process and both models, using the same argument order
as for `ReduceNativeAmplitude`. For raw input `"PolePreference" -> Automatic`
chooses reference replacements before native reduction. The prepared-batch
form preserves the references and remainders you supplied. The native time
excludes model loading, input/output, Mathematica reference assignment and
initial diagram preparation.

### Reproduce the completion timings

Set `HEPCAT_BATCH_BINARY` to the absolute path of the Release executable.
Run the following scripts in separate Wolfram kernel sessions from the
repository root.

```sh
WolframKernel -script csource/factorization_benchmark.wls
WolframKernel -script csource/factorization_sm_benchmark.wls
```

The [QED timings and validations](factorization-benchmark-results.json) include
both the in-memory solve and the round trip through the Mathematica bridge.
The two native worker modes receive the same diagram and channel data as the
serial Mathematica baseline. In addition to the raw channel checks, the QED
benchmark compares every massive-spin coefficient with the stored amplitude
at two conserved off-cut points and two electron masses. The [Standard Model
checks](factorization-sm-benchmark-results.json) include recovery of a missing
Higgs exchange, exact agreement with the full four-Higgs expression, and the
separate high-energy check on four-W scattering. On the four-W input the
seed passes the physical cuts and still requires the next completion stage.

On the eight-core Apple Silicon benchmark, the physically prepared mixed
three-photon case took 28.93 s in Mathematica, 0.098 s in serial C++, and
0.068 s in parallel C++ (0.111 s including the bridge). For four positive
photons, all 14 seed residues initially failed with either preparation. With
AllPhysical preparation, parallel completion took 0.560 s. With cyclic
preparation it took 0.217 s. The serial Mathematica call reached its 90 s
budget for each input. Both native results passed the independent off-cut
comparison. These preparation labels describe the input gauge choices.

## Complete the fixed-angle high-energy behavior

After completing the physical residues, call the next method on the same process.

```cpp
const auto& result = amp.complete_high_energy();
const auto& report = amp.last_high_energy();
std::cout << result.str() << '\n';
std::cout << report.route << " (maximum energy power " << report.bound << ")\n";
```

For four or more external legs, the default bound for an amplitude with $n$ legs is $E^{4-n}$. The method can also start from a supplied factorization result with `amp.complete_high_energy(seed, options)`. Use `high_energy_options::energy_bound` for a different theory bound and `workers = 1` for serial execution. A pure C++ caller can put rational assignments for related masses and couplings in `parameter_points`. For example, an electroweak model with $M_W=M_Z c_W$ needs assignments that satisfy that relation at every point. Without bindings the native scalar evaluator treats distinct symbols as independent.

Each check follows a fixed-angle deformation that preserves momentum conservation and every external mass shell. The solver computes exact Laurent coefficients above the allowed power. It first checks the full seed, so amplitudes that already have the required behavior return directly. If the seed grows too fast, the solver tries supplied local corrections, local pieces of retained remainders and the seed, then spinor contractions built from its external spin weights, masses and scalar factors. These corrections have no kinematic poles, so they preserve every physical residue. Independent directions in momentum space can be evaluated concurrently. All workers contribute to a single coefficient fit.

The search returns one representative that passes new kinematic tests. The validation report distinguishes full interpolation over the external spin variables from sampled spin projections. A coefficient left free by the fit can describe either a redundant spinor identity or a contact term whose growth already meets the bound. Growth alone cannot fix the latter. Use the model or an independent off-cut comparison to determine such couplings. The automatic contact search has a finite basis. If no tested correction works, the call reports failure. A seed with a spurious pole or reference dependence can require a different factorization continuation.

### Call from Mathematica

```wolfram
he = HEPCATNative`CompleteNativeHighEnergy[fit, qedModel, binary];
checked = HEPCATNative`CompleteNativeHighEnergy[
  fit, originalChannelRows, qedModel, binary, "ReturnDetails" -> True];
checked["Amplitude"]
checked["ValidationReport"]["Summary"]
```

Here `fit` is the external-mass pair or detailed factorization result. The bridge evaluates the model's parameter definitions at generic exact points. Supply `"ParameterPoints" -> {rules1, rules2, ...}` if the model requires special relations or if the automatic choices do not give rational masses and couplings. Passing the original channel rows runs Wolfram's `CheckAmplitudes` independently and requires its checks to pass. Its time is listed under `"ValidationSeconds"`. `"CompletionSeconds"` covers the native stage with the input already in C++.

To include the shell remainders when repairing a known seed, use `CompleteNativeHighEnergy[fit, batch, model, binary]`. Use `CompleteNativeHighEnergy[batch, model, binary]` to factorize a prepared native batch and run the high-energy stage in one process. The default output is `{externalMassRules, expression}` for each call.

The [measured comparisons](high-energy-benchmark-results.json) include four-W scattering, four-Higgs scattering and electron-positron annihilation with two, three and four photons. They report the native serial and parallel time, time including the bridge, peak process RSS, independent Wolfram validation and exact off-cut comparisons with the stored amplitudes. On the four-W input the native correction canceled growth through $E^4$ and matched the stored amplitude at both independent off-cut points. The median native times were 4.51 s serial and 1.76 s with eight workers. Peak process RSS rose from 5.78 MiB in serial execution to 14.95 MiB in parallel. The Mathematica call on the same input returned unresolved after 17.80 s.

Set `HEPCAT_BATCH_BINARY` to the absolute path of the Release executable and run

```sh
WolframKernel -script csource/high_energy_bridge_tests.wls
WolframKernel -script csource/high_energy_benchmark.wls
```

## Representation and identities

The reader accepts explicit Wolfram-style expression trees such as `Plus[x,Times[-1,y]]` and `SpinorChain[Spinor["Spin","Angle",1],Spinor["Spin","Angle",2]]`. Numeric algebra uses exact integers and rational numbers through GMP. Model parameters keep their full symbolic identity. Identical subexpressions have one node in an amplitude's storage. Candidate rewrites use temporary storage which is released at the end of a call. Input transfer parses the tree and interns identical nodes. Collection of like terms, algebraic normalization and identity selection occur inside the measured reduction.

The reducer supports chain reversal, external Dirac identities, massless momentum splitting, repeated momentum contractions, explicit massive spin-index contractions, short traces, Schouten identities, momentum conservation, common-factor extraction and bounded collection across terms. External masses and supplied subset masses simplify scalar products. Subsets and their complements have the same invariant mass. Propagator denominators stay intact, and inverse factors use external identities alone. General symbolic coefficient factorization, reference-spinor search, and the full identity search of Mathematica preparation are outside this prototype. For the QED benchmark the photon references are fixed identically before any timing.

A numerator can get shorter after passing through a longer intermediate form. For example, two Schouten substitutions may each introduce the same bracket product. The reducer pairs substitutions whose new product cancels exactly, including when massive external spinors occur. It also tries a bounded best-first search when the denominator already contains a sum or a spinor chain with a momentum sum. The search rewrites the numerator and cancels the factor only when polynomial division over the rationals gives zero remainder. A massive momentum stays inside its spinor chain unless an applicable external identity reduces it. The pole search uses external kinematics only. These choices adapt the search and denominator treatment of [Yifan Fei and Zhen Liu, Sections 3.1 and 3.2](https://arxiv.org/html/2611.10115v1#S3).

For example, reduce the stored four-point SM amplitude with an incoming anti-down quark, up quark, $Z$ and $W^-$ from the repository root.

```cpp
hepcat::model sm("models", 2, {}, 4);
auto amp = sm.retrieve_amplitude({"D", "u", "Z", "W-"});
amp.reduce();
std::cout << amp.complexity() << '\n' << amp.plain_text() << '\n';
```

In the December 2026 comparison the stored expression scored 109, the previous reducer reached 38 and the paired substitutions reached 34. The reduced expression passed the physical residue checks and a signed comparison at 10,000 phase-space points with the independent SM Feynman model.

When internal shells are supplied, the stored remainder represents the difference between the ordinary external-only reduction of the input and its chosen numerator-shell continuation. If a discarded numerator factor cancels a propagator, its amplitude remainder can be a finite nonzero term. Several cuts give one combined remainder. This preserves cross terms and avoids assigning them arbitrarily to individual cuts. Calling `discarded_remainder()` returns an amplitude with just the external assumptions. The original off-cut expression equals the current expression plus its accumulated remainder wherever the input rational expression is defined. With external assumptions alone there is no discarded remainder. A time-limited identity search in a different implementation may produce another equivalent form.

## Build and run

Use CMake 3.18 or newer, a C++17 compiler, and the GMP development headers and libraries including `gmpxx`. From the repository root run

```sh
cmake -S csource -B tests/results/native-reduce-build -DCMAKE_BUILD_TYPE=Release
cmake --build tests/results/native-reduce-build
ctest --test-dir tests/results/native-reduce-build --output-on-failure
```

If GMP is installed under a nonstandard prefix, pass its directory using `-DCMAKE_PREFIX_PATH=...`. Link your program to the `hepcat_reduce` CMake target and include `amp_expression.hpp` or `hepcat.h`. The Mathematica package and its notebooks can be used independently of the native build.

## Reproduce the comparison

A licensed Wolfram kernel is needed only for generating the diagram inputs, running the Wolfram baselines and independently checking agreement. The Python driver samples process RSS on macOS and Linux. From the repository root run

```sh
python3 csource/benchmark.py --kernel /path/to/WolframKernel \
  --binary tests/results/native-reduce-build/hepcat-reduce \
  --out tests/results/native-reduce-benchmark --repeats 3
```

The driver uses fresh processes serially. Each language loads or parses its input before the clock starts. The C++ timer covers `amp.reduce()`, including trial storage, the selection of the final result, and releasing intermediates. Rendering, output files, diagram construction, model loading and cross-checks are outside the clock. The native CLI also records import and export time separately. Both engines receive the same exact sums of HEPCAT diagrams, with model mass labels resolved before timing. This includes the internal exchanged-particle mass labels already supplied by each diagram. Scalar products of momenta are left off the internal shells. For the electron and positron with two, three, or four photons, every diagram uses the same cyclic choice of reference for each external photon. These inputs contain 2, 6, and 24 diagrams. The six-diagram vector process uses the notebook ordering `W+, W+, W-, W-`. All four inputs use external shells alone. These benchmarks measure simplification of a diagram sum before factorization completion.

For memory, the controller samples the resident bytes of each already-initialized process from the start to the end of the timed operation. The baseline includes the process, its runtime, and the input. The sampled peak minus baseline indicates extra resident memory during reduction. The prepared Wolfram expression can vary between repetitions because preparation has time budgets. The driver keeps each timed output and includes it in validation. Sampling can miss brief allocations, especially on the small QED case. On macOS and Linux the native benchmark also records the OS process high-water mark immediately before and after reduction. Wolfram's internal evaluation peak is reported separately in the run records.

Validation compares the input, the native result, `ReduceSpinorProducts`, and external-only `PrepareAmplitudes`. It uses conserved exact kinematics away from poles and checks all coefficients of the external spin variables with no sign adjustment. For the two-photon case the driver additionally checks equality symbolically with the charge, mass, spins and kinematics free on the rational chart. The higher-point tests verify that the exact rational momenta conserve momentum, put every external leg on shell, and keep the test away from physical poles, singular references and collinear photons.

### How the four-vector reduction works

The original C++ reduction scored 1,038 on the six-diagram WWWW sum. A saved Mathematica preparation of the same input scored 788. Its output contained no step history. In a fresh preparation with `"ReturnDetails" -> True`, the first four-leg tensor pass reduced the score from 2,232 to 746. The later tensor pass brought it to 742. A second independent trace followed 2,232 to 755 to 742 and recorded the method `OfficialSchoutenRewriteAndChainwiseExternalDirac` in both score-changing passes. Preparation has a time budget, so later runs can stop at different equivalent expressions. To inspect a fresh trace, append `--cases wwww --modes trace` to the benchmark command after generating the inputs. The trace records the changed stages, their scores and the types and counts of the recorded identity witnesses in `wwww-trace.json`.

One of the identities used by the Mathematica tensor pass is Schouten with a momentum acting on an external spinor,

$$
\langle a b\rangle\langle c|p|d]
-\langle a c\rangle\langle b|p|d]
+\langle b c\rangle\langle a|p|d] = 0.
$$

If momentum conservation places an external momentum next to its own spinor, the external Dirac equation removes it in exchange for the mass. This can make terms from different powers of an external mass combine. A single Schouten exchange can initially increase the number of terms even when two exchanges together shorten the numerator.

The native reducer works with exact coefficients inside each denominator group. It tries local coefficient cancellations and, for four massive vector legs, compares simultaneous combinations of identities in several external momentum bases. It recognizes that case by the number of spinors on each leg. The identities include the bare-bracket and momentum-inserted Schouten relations and the determinant of two sandwiches containing the same external momentum. A floating-point search proposes monomials to eliminate. Rational elimination using the generated identities constructs the candidate, and the reducer compares its complexity with the best expression already found. The native routine receives only the diagram sum and its external mass list in this comparison.

### Measured comparison

Measured on macOS arm64 with Apple clang 21.0.0, a Release build, and Wolfram 15.0.0. Times are medians of three fresh processes. Peak and extra RSS are the largest sampled process RSS during a call and the largest increase above the post-import baseline, in MiB. Mathematica's public `SpinorExpressionComplexity` supplies the final score for every method.

| Input | Operation | Reduction time | Peak RSS | Extra RSS | Output complexity |
|---|---|---:|---:|---:|---:|
| Two photons (++) | C++ reduce | 0.442 ms | 1.97 | 0.36 | 18 |
|  | Mathematica reduce | 13.86 ms | 311.83 | 1.20 | 18 |
|  | Mathematica prepare | 1.328 s | 346.05 | 37.25 | 18 |
| Four W bosons | C++ reduce | 2.289 s | 15.27 | 13.20 | 695 |
|  | Mathematica reduce | 0.135 s | 322.56 | 6.02 | 2232 |
|  | Mathematica prepare | 37.46 s | 433.69 | 117.98 | 760, 751 |
| Three photons (++−) | C++ reduce | 20.85 ms | 2.80 | 1.16 | 272 |
|  | Mathematica reduce | 5.059 s | 192.64 | 8.84 | 810 |
|  | Mathematica prepare | 15.94 s | 303.42 | 118.80 | 212 |
| Four photons (++++) | C++ reduce | 0.470 s | 6.58 | 4.83 | 932 |
|  | Mathematica reduce | 42.77 ms | 187.84 | 2.88 | 9792 |
|  | Mathematica prepare | 12.58 s | 350.11 | 168.00 | 9792 |

All 36 timed outputs matched their input at every spin and sample. The native result was byte-identical across repetitions for each input. The native WWWW expression scored 695. Relative to the archived 788 expression, its expanded numerator has 19 fewer one-insertion monomials, two more bare monomials, and the same number with two insertions. Under HEPCAT's weights this accounts for the 93-point difference. On this machine the deeper native search increased the old native time from 0.209 s to 2.29 s and the peak RSS from 5.66 MiB to 15.27 MiB. Against the current full Mathematica preparation it took about one sixteenth of the time. The benchmark validation includes the 788 ceiling for this exact input.

The mixed three-photon case illustrates the remaining gap in the native identity search. Mathematica preparation finds a representation with score 212, compared with 272 from C++. On four positive-helicity photons C++ reduces the score from 9,792 to 932. Mathematica's bare reduction finishes quickly on that input and reduces the leaf count from 3,745 to 2,228 while retaining the same public complexity score. All comparisons here use the original diagram sums, so the numbers describe reduction before amplitude completion.

The [run records](benchmark-results.json) include each repetition's timing, peak memory, input and output hashes, parameter choices and exact test coordinates.

### Independent single-flavor QED reference

Link the optional CMake target `hepcat_qed_sewing` and include `qed_sewing.hpp`.
`generate_qed_amitude` takes the all-incoming process, the two on-shell QED
sewing blocks and a pole preference. It returns a signed permutation sum
with the internal spins contracted. The electron, positron and photon labels
are `e`, `E`, `A.+` and `A.-`. The method covers connected tree processes
from four legs with a massive electron. The upper limit on label masks is 64.
The number of labeled sewings limits practical multiplicity much earlier.

```cpp
hepcat::model vertices("models", 3);
hepcat::model blocks("tests/reference-models/qed-sewing", 3, vertices.parameter_scope());
auto sewn = hepcat::generate_qed_amitude({"e","E","A.+","A.-"}, blocks,
                                        hepcat::generation_references::physical);
auto formula = sewn.expanded();  // Ordinary amp_expression for small processes
auto evaluate = sewn.evaluator(hepcat::validation::model_parameters(blocks));
```

Pass a HEPCAT on-shell phase-space point to `evaluate` to obtain the signed
complex amplitude at its external spin state. For large processes,
`compact_expression()` retains the signed permutation groups, polarization
projections and common denominator. `orbit_count()` counts the independently
sewn charged topologies. `labeled_sewings()` counts their labeled images.
Only the optional QED library implements this method. The ordinary C++
`amplitude::construct` function uses the same implementation for QED and the SM.
The `qed_sewing_reference` regression and `check_qed_sewing_madgraph` benchmark exercise this optional QED-specific construction. The separate `hepcat-qed-formulas` target runs the explicit equal-helicity conjectures and their precision replays.
