#pragma once
#include "amp_expression.hpp"
#include <optional>

namespace hepcat {
class amplitude;
class model;

// An explicit trial for a fully massive scalar, fermion or vector sector with at least
// two nonscalar legs. Exact external color tensors are retained. The supplied lower-point amplitudes must be
// complete. The caller must establish constructibility of this polarization shift for the theory. The
// returned DAG can contain removable poles in shift parameters and coherent spinors. Its expanded print form
// and physical helicity projection can be large.
struct transverse_expression_options {
    bool vanishing_boundary = false;
    std::size_t max_arena_nodes = 500000;
    std::size_t max_chain_terms = 8192;
    unsigned shift_variant = 0;
};
struct transverse_expression_result {
    std::optional<amp_expression> expression;
    std::string detail;
    std::size_t cuts = 0, unique_nodes = 0, expanded_nodes = 0;
    std::size_t regularity_witnesses = 0;
};
// Does not generate diagrams or mutate the process. Call
// generate_factorization_products() before requesting this representation.
transverse_expression_result reconstruct_transverse_expression(const amplitude &, const model &vertices,
                                                               const transverse_expression_options & = {});
} // namespace hepcat
