#pragma once

#include "spinas_export.hpp"
#include "spinas_spin_schedule.hpp"
#include "spinas_spin_tensor.hpp"
#include <algorithm>
#include <cmath>

namespace hepcat::spinas_detail {

// Estimate the extra cost of compiling arithmetic instead of a graph reader.
// Count instructions after sharing, including all helicities supplied by
// permutation. Native source also repeats work across color coefficients.
// Cap that factor because large color spaces can use tables of their own.
inline bool prefer_graph(double instructions, std::size_t color_basis, bool higher_spin,
                         std::uint64_t calls) {
    const double work = instructions * std::min<std::size_t>(color_basis, 8);
    const double source_bytes = work * (higher_spin ? 150. : 110.);
    // Keep small kernels native. Bound the size of the source even when
    // the caller expects enough evaluations to amortize a long build.
    if (source_bytes <= 1.e6) return false;
    if (source_bytes >= 32.e6) return true;

    // Matched single-core builds took 16 to 27 microseconds per byte
    // of native source and about 2.5 s for the reader. Use the cheaper
    // native slope. Charge the graph for its observed extra time per
    // instruction and sum even where it might save arithmetic. Times
    // below are in ns. See Documentation/Source/SPINAS-graph.md.
    const double saved_build = 16000. * source_bytes - 2.5e9;
    const double extra_per_sum = work * (higher_spin ? 17. : 8.);
    return saved_build > double(calls) * extra_per_sum;
}

// Count the work unique to each implementation of an external spin sum.
// The amplitude, polarized entry points, point caches and final color metric
// are present in every choice, so their cost cancels. The weights below are
// approximate CPU nanoseconds for optimized double precision. Keep them
// independent of species, masses, process names and validation results.
inline double total_cost(const spinas_spin_plan& p, std::uint64_t calls) {
    return p.generation_ns + p.compilation_ns + double(calls) * p.evaluation_ns;
}

inline spinas_spin_plan scalar_plan(double scalar_ns) {
    return {"scalar", 0, scalar_ns, 0, 0, scalar_ns};
}

// One emitted assignment can contain many operands. A long sum or product
// should not count as a single operation. Only the emitter's arithmetic
// separators are significant, never the names of the operands.
inline double assignment_ns(const std::string& rhs, bool track) {
    double ns = 0.8;
    for (std::size_t i = 1; i + 1 < rhs.size(); ++i) {
        if (rhs[i-1] != ' ' || rhs[i+1] != ' ') continue;
        if (rhs[i] == '*') ns += 2.4;
        if (rhs[i] == '+') ns += 0.8;
        if (rhs[i] == '/') ns += 12;
    }
    // GCC can fuse and vectorize ordinary complex arithmetic. Tracking
    // cancellation propagates a separate error estimate through every op.
    return ns * (track ? 5. : 0.26);
}

struct spin_work {
    double columns = 1, projections = 1;
    unsigned vectors = 0;
    explicit spin_work(const std::vector<int>& ranks) {
        for (int rank : ranks) {
            columns = std::ldexp(columns, rank);
            projections *= rank + 1;
            vectors += rank > 1;
        }
    }
    double scalar(const std::vector<std::string>& rhs, bool track) const {
        double ns = 6;
        for (const auto& s : rhs) ns += assignment_ns(s, track);
        // A longitudinal vector calls the polarized component twice. Its
        // spinor assignments and normalization are set up once per projection.
        return columns * ns + projections * (4 + 90 * vectors);
    }
};

inline spinas_spin_plan staged_plan(const spin_schedule& schedule,
                                   const std::vector<std::string>& rhs,
                                   bool track, double scalar_ns) {
    const std::size_t legs = schedule.legs.size();
    std::vector<bool> active(legs + 1);
    double eval = 0;
    for (std::size_t j = 0; j < rhs.size(); ++j) {
        const int stage = schedule.stage[j];
        if (!active[stage]) {
            eval += std::ldexp(7., stage);
            active[stage] = true;
        }
        eval += std::ldexp(assignment_ns(rhs[j], track) + (schedule.shared[j] >= 0 ? 2 : 0), stage);
    }
    // Subset ordering, rewriting shared temporaries and emitting stage calls.
    return {"staged", schedule.shared_count, scalar_ns,
            10. * legs * (1u << legs) + 200. * rhs.size(),
            1.e6 * (legs + 1) + 1500. * schedule.shared_count, eval};
}

// Compiling a stream of constant indices costs less than compiling the
// same number of arithmetic statements. Estimate the two separately.
constexpr double tensor_compile_floor_ns = 95.e6;
inline spinas_spin_plan tensor_plan(const tensor_work& w, double scalar_ns,
                                    bool track, const std::vector<std::string>& prelude) {
    const double statements = w.inputs + prelude.size();
    const double generation = 650. * (w.instructions + statements) + 45. * w.words;
    const double compilation = tensor_compile_floor_ns + 3400. * w.words + 210000. * statements;
    double eval = w.tiles * (7. * w.instructions + w.inputs + w.copies +
                             (track ? 12. : 2.5) * w.products +
                             (track ? 4. : 0.8) * w.additions);
    for (const auto& s : prelude) eval += assignment_ns(s, track);
    return {w.tiles > 1 ? "tiled" : "tensor", w.coefficients, scalar_ns, generation, compilation, eval};
}

// A combined program supplements the fixed-spin entry points, so charge
// its full build cost. Leave a margin for less favorable cache locality.
inline bool prefer_joint(const spinas_spin_plan& joint, double separate_ns,
                         std::uint64_t calls) {
    return calls && separate_ns > 0 && total_cost(joint, calls) < 0.92 * calls * separate_ns;
}

inline bool prefer_color_workspace(size_t instructions, size_t inputs,
                                   size_t budget, std::uint64_t calls) {
    // Convert signed leaf/intermediate lookups to one set of direct
    // offsets when the scratch fits and we can amortize the index rewrite.
    return calls >= 8 && instructions >= 8 && inputs + instructions <= budget;
}

} // namespace hepcat::spinas_detail
