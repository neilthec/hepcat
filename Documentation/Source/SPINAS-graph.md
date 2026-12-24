# Evaluating a Spinor Expression with SPINAS

A large expression may use the same spinor product thousands of times.
HEPCAT can store that product once, record which operations use it and
evaluate this graph directly at each phase-space point. This avoids generating
and compiling a long C++ expression. It does not change how the amplitude was
constructed or which poles it contains.

## Evaluate a family in memory

Use the same model and vector of `hepcat::spinas_component` objects as for
`write_spinas_process`. Each component contains the all-incoming particle
names and the corresponding `amp_expression`. Supply physical momenta in
that same leg order. Incoming positions are zero based and default to the
first two legs.

```cpp
#include "numerical.hpp"

ldouble rate(const hepcat::model& model,
             const std::vector<hepcat::spinas_component>& family,
             const std::vector<hepcat::numerical_process::point>& points) {
    hepcat::numerical_process process(model, family);
    process.set_widths_enabled(false);  // for a zero-width comparison
    ldouble total = 0;
    for (const auto& p : points) {
        process.set_momenta(p);
        total += process.amp2();
    }
    return total;
}
```

Build the process once outside the integration loop. Each point is a vector
of arrays `{E, px, py, pz}`. Use one process per worker. Copies share immutable
instructions and have separate parameters, momenta and workspaces.
Use C++17, include the SPINAS headers and link HEPCAT and SPINAS with the
same SPINAS precision setting as the library. See the
[benchmark](../../tests/benchmarks/spinas-graph.cpp) for a complete example.

| Call | Result at the current point |
| --- | --- |
| `amp(spins, colors)` | Signed complex amplitude. Omit colors for singlets. |
| `amp_squared(spins)` | Squared amplitude summed over colors, with all external spins fixed. |
| `fixed_helicity_spin_sum(row)` | Sum over colors and massive spins for one physical massless helicity row from `project().helicities`. |
| `spin_sum()` | Sum over colors and all supplied spin states. |
| `amp2()` | Spin sum times the project's normalization, including initial averages and the final-state symmetry factor. |

Use twice the physical spin projections and number colors from zero.
Model widths are enabled initially. To vary a parameter, copy
`get_parameters()`, edit the entry identified by `project().parameter_names`
and call `set_parameters(values)`. Set the momenta again after changing
parameters or switching widths. The call `amp2_batch(points)` evaluates
several points together and returns one normalized value per point in
input order. It clears the current point.

## How the graph evaluates the spin sum

The calculation starts from the supplied expression with all internal
spin sums already contracted. HEPCAT shares sums of momenta, matrix
products and the initial segments of spinor chains. It groups the arithmetic
operations by the external spinor columns they depend on. A polarized
calculation reuses temporary storage after the last use of each result.

For a sum over external spins HEPCAT can carry the spin coefficients through
the graph. For example, the two spinors of a massive vector give the three
coefficients

```text
a(-) b(-),    a(-) b(+) + a(+) b(-),    a(+) b(+).
```

The middle coefficient contributes half its squared modulus. The two
products must interfere before squaring. Common factors can be taken out
of a sum before forming these coefficients. The color sum retains the
interference between all color tensors.

If the coefficient calculation exceeds the workspace budget or the cost
estimate favors separate states, the graph changes one spinor column at a
time and reevaluates only the affected operations. The budget
`max_spin_coefficients` applies to optional coefficient schedules. It does
not cap the memory for the graph, kinematics or coherent spin sums.
`projected_rows()` counts helicity rows using coefficient schedules,
`operation_count()` counts instructions in the polarized graphs, and
`workspace_bytes()` reports allocated arithmetic scratch space. Measure
process memory separately.

## Export a standalone process

```cpp
hepcat::spinas_export_options options;
options.name = "scattering";
options.numerical_method = hepcat::NumericalMethod::Graph;
auto project = hepcat::write_spinas_process(
    "tests/results/scattering", vertices, family, options);
```

The default `Automatic` selection considers the graph for optimized exports
when the sum of the expressions' `leaf_count()` reaches `graph_leaf_threshold`
(default 10,000,000). This is a guide to source size. Compiled arithmetic
can run faster for smaller expressions. Automatic selection retains compiled
code for unsupported graph operations and for color singlets that use the
native cancellation checks for exchangeable bosons and inverse spinor
chains. Explicit graph evaluation preserves the supplied ordering and does
not perform that numerical retry. Choose `Compiled` to keep the native
emitter. Readable source requires that emitter. The in-memory
`numerical_process` always uses a graph.

A graph export includes a small C++ reader, runtime headers and
`process.hcg`. Keep the matching data file when copying a build. The reader
loads it once from the source directory or the working directory. To specify
its location, set `HEPCAT_GRAPH_FILE` before creating the first instance.
A mismatched or damaged file raises an error. Treat the file as generated
output and regenerate it with its reader if the format changes.

## Compare the two paths

With SPINAS built in its usual `build` directory, run the following from
the HEPCAT root. Use a fresh output directory for each measurement.

```sh
export HEPCAT_SPINAS_DIR="$PWD/../spinas"
out=tests/results/graph-trial
cmake -S csource -B "$out/tools" -DBUILD_TESTING=ON -DCMAKE_BUILD_TYPE=Release \
    -DSPINAS_ROOT="$HEPCAT_SPINAS_DIR"
cmake --build "$out/tools" --target hepcat-spinas-graph
"$out/tools/hepcat-spinas-graph" . qed2 "$out/points.tsv" 256 5 --batch --export "$out/project"
cmake -S "$out/project" -B "$out/build" -DCMAKE_BUILD_TYPE=Release
cmake --build "$out/build" --target replay
"$out/build/replay" "$out/points.tsv" 5
```

Replace `--export` with `--export-graph` to check the saved graph against the
in-memory calculation. The first run times preparation and evaluation
separately. The second reads back the same physical momenta, spins and
colors. It reports signed and squared differences, including raw relative
errors and the number of near-zero states that needed a roundoff allowance.
The spin-summed comparison uses a relative tolerance of 1e-8. These tests
compare numerical implementations of the same expression. Validate the
amplitude itself independently.
