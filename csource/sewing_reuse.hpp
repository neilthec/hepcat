#pragma once
#include "reduce.hpp"
#include "generation_plan.hpp"
#include "sewing_blocks.hpp"
#include <tuple>

namespace hepcat::generation {
struct adjoint_frame;
// A slot identifies a linear spin sum, including the off-pole prescription.
// The orientation and species-dependent factors live in its two operands.
struct spin_cut {
    std::size_t width;
    Id momentum, mass, denominator;
    int rank;
    bool operator<(const spin_cut& b) const {
        return std::tie(width, momentum, mass, denominator, rank) <
               std::tie(b.width, b.momentum, b.mass, b.denominator, b.rank);
    }
};

class sewing_batch {
    Algebra& a;
    sewing_reuse_report& report;
    bool separate_projections, collect_both_ends;
    using cuts = std::vector<spin_cut>;
    struct product {
        Id expression;
        cuts pending;
    };
    std::vector<product> rows;
    std::unordered_map<Id, bool> deferred;
    bool needs_frame(Id);
    void eliminate(const spin_cut&, std::vector<product>);

  public:
    sewing_batch(Algebra& arena, sewing_reuse_report& r, bool separate = false, bool wide = true)
        : a(arena), report(r), separate_projections(separate), collect_both_ends(wide) {}
    bool collect(Id, cuts);
    Id finish();
};

// Collect eligible products before internal spin contraction. Other terms
// still pass through the ordinary sewing and reference-continuation code.
bool shareable_tree(Algebra&, const model&, const std::vector<std::string>&, const plan&);
Id sew_into_batch(Algebra&, const model&, const std::vector<std::string>&, const plan&, sewing_batch&,
                  const adjoint_frame* frame = nullptr);
} // namespace hepcat::generation
