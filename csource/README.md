# Native amplitude generation, reduction, completion and validation

Include [hepcat.hpp](hepcat.hpp) and link against the CMake target
`hepcat_reduce`. The header gives you the amplitude, model, spinor identity,
and validation interfaces, including SPINAS export and the CalcHEP and
MadGraph integrations. It prints the HEPCAT version and a short welcome
message once at program startup on standard error, leaving standard output
available for calculation results.

For supported colorless tree processes the CalcHEP and MadEvent integrations
use the same pointlike beam energy and acceptance by default. For example,
`options.integration_cuts["BeamEnergy"] = 250;` sets 250 GeV per beam, and
`options.integration_cuts["pta"] = 15;` sets a 15 GeV minimum photon transverse
momentum. Set `options.matched_integration_cuts = false;` to use the backend
defaults. Existing `external_options::photon_cuts` overrides are supported for
all-photon final states. See the [QED example](../examples/README.md) for
the default cuts, CalcHEP aliases and numerical integration commands.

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

A catalog calculation can supply `construct_options::symmetry_candidates` with
spinor expressions obtained by transforming an already constructed process.
The constructor generates the target's own lower-point products and checks
the signed residues, high-energy bound, locality and reference independence.
A nonzero lower-point residue fixes any overall rational normalization, including the crossing sign. The other checks use independent samples. If every image fails, ordinary construction
continues. An attached Feynman model is consulted during final validation.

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

## Construct an amplitude in C++

Start with the [worked QED examples](../examples/README.md) for construction, catalog lookup,
validation and SPINAS export. The native exporter defaults to `spinas_code_style::optimized`.
Set `spinas_export_options::code_style` to `spinas_code_style::readable` to emit
named SPINAS products such as `a12a.v(ds1, ds2)`, named propagator denominators,
one formula per helicity, and straightforward spin loops. Chains with compound
momentum insertions use explicit chiral matrices. Both styles use the same
polarized and spin-summed API.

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
    hepcat::model feynman("models/reference/calchep", 2);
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

To retrieve the catalog expression in the same example, call
`channels.retrieve_amplitude({"e", "E", "A.+", "A.+", "A.-"})`.
This uses the public model table. An absent entry returns the zero expression.
The QED driver can validate a retrieved expression with `--retrieve`.

The amplitude column uses angle and square brackets. For example, `[13]<24>` is the product of two brackets. In `<1,(2+3),4]`, the insertion is the sum of momenta 2 and 3. The particle table identifies the ordinary massive and massless spinors. A marked endpoint such as `p3` in `<p3,1>` is a polarization spinor that still needs its photon reference choice.

The table syntax is `LegOrbit[groups;projections;common;formula]`. The last field is the spinor formula to sum. For example, `-1.3,+5.6` antisymmetrizes legs 1 and 3 and symmetrizes legs 5 and 6. The reader permutes the external labels, applies the listed substitutions to marked polarization endpoints, and multiplies the sum by the common factor. The rule `A5=6` takes the angle endpoint of photon 5 from leg 6. The rule `A5=5@1` uses the square spinor of leg 5 contracted with momentum 1. A dash denotes an empty group or substitution list.

## Validate the final amplitude

Give the process its elementary model, lower-point amplitude model and, optionally, a separate CalcHEP model. Here the first two external legs are the incoming electron and positron. The stored analytic expression uses all momenta incoming.

```cpp
#include "hepcat.hpp"
#include <iostream>

int main() {
    hepcat::model vertices("models", 3), channels("models", 4);
    hepcat::model rules("models/reference/calchep", 2);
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

For the two runnable programs, external installations and example commands,
see the [publication README](../README.md). The
[development guide](https://github.com/neilthec/hepcat/tree/3d6ef3e85434cc57f231a70abf617f3ae357765d/csource/README.md) gives additional worked derivations,
performance measurements and research drivers at the revision used here.
