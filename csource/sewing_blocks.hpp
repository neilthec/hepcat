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
};
std::optional<matched_vertices> match_vector_blocks(const model& elementary, const model& four_point);

// This step has no factorization model, target data, or validation inputs.
amp_expression sew_matched_trees(const matched_vertices&, const std::vector<std::string>& particles,
                                 std::size_t& tree_count);
} // namespace hepcat::generation
