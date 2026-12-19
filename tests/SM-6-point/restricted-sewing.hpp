// Shared by the five- through eight-point runners and the reuse benchmark.
// Read the seed files without a multiplicity cutoff so extra rows fail.
#pragma once
#include "sewing_model.hpp"
#include <algorithm>
#include <stdexcept>
#include <utility>

namespace sm_seeds {
inline void verify_multiplicity(const hepcat::model& input, std::size_t multiplicity, std::size_t count) {
    if (input.is_feynman() || input.vertices().size() != count ||
        std::any_of(input.vertices().begin(), input.vertices().end(), [multiplicity](const auto& v) {
            return v.legs.size() != multiplicity || v.pending_constructive_derivation;
        }))
        throw std::invalid_argument("Expected exactly " + std::to_string(count) + " complete " +
                                    std::to_string(multiplicity) + "-point rows in the restricted SM model");
}

inline bool elementary_only(const hepcat::model& primary) {
    if (primary.vertices().size() != 72) {
        verify_multiplicity(primary, 3, 71);
        return false;
    }
    std::size_t scalar = 0;
    for (const auto& row : primary.vertices()) {
        if (primary.is_feynman() || row.pending_constructive_derivation)
            throw std::invalid_argument("Expected complete constructive SM interactions");
        if (row.legs.size() == 3) continue;
        if (row.legs != std::vector<std::string>(4, "h"))
            throw std::invalid_argument("Expected hhhh as the only local four-point interaction");
        ++scalar;
    }
    if (scalar != 1) throw std::invalid_argument("Expected one local hhhh interaction");
    return true;
}

struct prepared {
    hepcat::generation::matched_vertices blocks;
    std::size_t complete_inputs;
    const char* route;
};

inline prepared prepare(const hepcat::model& primary, const std::filesystem::path& seeds) {
    if (elementary_only(primary)) {
        if (std::filesystem::exists(seeds / "amps2.mdl"))
            throw std::invalid_argument("The elementary seed directory must contain model 1 alone");
        auto sewing = hepcat::make_sewing_model(primary);
        if (sewing.inputs != std::vector<std::vector<std::string>>{{"h","h","h","h"}} ||
            sewing.blocks.corrections != 9)
            throw std::runtime_error("Expected nine local terms from the SM cubics and the hhhh vertex");
        return {std::move(sewing.blocks), 0, "ElementarySewing"};
    }
    // Optional paired controls use the complete hhhh amplitude or the
    // original nine amplitudes. These files are absent in the default run.
    const hepcat::model four(seeds, 2, "SM");
    if (four.vertices().size() == 9) {
        // Reproduce the original calibration only for a legacy seed directory.
        verify_multiplicity(four, 4, 9);
        auto legacy = hepcat::generation::match_vector_blocks(primary, four);
        if (!legacy || legacy->corrections != 9)
            throw std::runtime_error("Could not match all nine legacy SM inputs");
        return {std::move(*legacy), 9, "FourPointMatchedSewing"};
    }
    verify_multiplicity(four, 4, 1);
    const auto& legs = four.vertices().front().legs;
    if (legs != std::vector<std::string>(4, "h"))
        throw std::invalid_argument("Expected hhhh as the only complete four-point input");
    auto sewing = hepcat::make_sewing_model(primary, four);
    if (sewing.inputs.size() != 1 || sewing.inputs.front() != legs || sewing.blocks.corrections != 9)
        throw std::runtime_error("Expected nine local terms from the SM cubics and hhhh");
    return {std::move(sewing.blocks), 1, "CubicScalarSewing"};
}
} // namespace sm_seeds
