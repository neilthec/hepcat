#pragma once
#include "model.hpp"
#include <optional>
#include <array>
#include <map>
#include <gmpxx.h>

namespace hepcat::generation {
// A constructive vertex model with local four-point remainders matched
// in the same vector basis that will be used on internal lines.
struct matched_vertices {
    model vertices;
    std::size_t corrections = 0;
    // Keep a polarization slot open until the external reference frame or
    // the two spinors of the adjoining charged current have been selected.
    std::map<std::vector<std::string>, std::array<mpq_class,3>> open_contacts;
    std::map<std::string,mpq_class> adjoint_contacts;
    // The analytic rule orders the remaining charged port before the neutral
    // at each end. Legacy fits use the order of the slots in the file.
    bool charged_first = false;
};
// Derive the regular products analytically from the supported minimal cubic
// tensors. Scalar inputs can be vertices or complete four-scalar amplitudes.
bool minimal_adjoint_pair(const model&, const std::string&);
matched_vertices collect_cubic_sewings(const model& cubic, const model& scalars, bool elementary,
                                        std::vector<std::vector<std::string>>& selected);
// With a selection log, also accept a cubic model needing no contact.
std::optional<matched_vertices> match_vector_blocks(const model& elementary, const model& four_point,
                         std::vector<std::vector<std::string>>* selected = nullptr);

// This step has no factorization model, target data, or validation inputs.
struct sewing_reuse_report {
    std::size_t inputs{}, distinct_contractions{}, reused_contractions{}, grouped_summands{};
    // Finer-grained savings within contractions. These do not change the tree count.
    std::size_t collected_spin_terms{}, reused_projectors{};
};
amp_expression sew_matched_trees(const matched_vertices&, const std::vector<std::string>& particles,
                                 std::size_t& tree_count);
amp_expression sew_matched_trees(const matched_vertices&, const std::vector<std::string>& particles,
                                 std::size_t& tree_count, sewing_reuse_report* reuse);
// Independent tree-by-tree reference for signed comparisons and benchmarks.
amp_expression sew_matched_trees_explicit(const matched_vertices&, const std::vector<std::string>& particles,
                                          std::size_t& tree_count);
} // namespace hepcat::generation
