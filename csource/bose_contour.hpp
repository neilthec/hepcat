#pragma once

#include "model.hpp"
#include "model_expression.hpp"

namespace hepcat::construction_detail {
// Fix both shifted legs. Reordering two spectators of the same field can
// expose another factorization of a lower block without a new shift.
using spectator_pair = std::pair<std::size_t, std::size_t>;
inline std::optional<spectator_pair> bose_spectators(const model& lower,
        const std::vector<std::string>& legs, int square, int angle) {
    auto shifted = [&](std::size_t i) { return int(i+1) == square || int(i+1) == angle; };
    for (std::size_t i = 0; i < legs.size(); ++i) {
        if (shifted(i)) continue;
        const auto& particle = lower.particle(legs[i]);
        if (particle.spin2 != 2 || particle.mass != "0") continue;
        auto partner = legs[i];
        if (partner.size() < 3 || partner[partner.size()-2] != '.' ||
            (partner.back() != '+' && partner.back() != '-')) continue;
        partner.back() = partner.back() == '+' ? '-' : '+';
        for (std::size_t j = i+1; j < legs.size(); ++j)
            if (!shifted(j) && legs[j] == partner && &lower.particle(legs[j]) == &particle)
                return spectator_pair{i,j};
    }
    return {};
}

// Restore the target's spinor, momentum and color labels before comparing
// costs. The caller still has to test the entire signed target inventory.
inline std::optional<amp_expression> shorter_bose_image(const amp_expression& original,
        const amp_expression& partner, spectator_pair swap, const std::vector<std::string>& masses) {
    if (partner.leaf_count() > original.leaf_count()) return {};
    Algebra a;
    std::vector<Id> labels;
    for (std::size_t k = 1; k <= masses.size(); ++k) labels.push_back(a.integer(k));
    std::swap(labels.at(swap.first),labels.at(swap.second));
    const Id restored = model_detail::relabel_external(a, validation_detail::import_expression(a,partner), labels);
    amp_expression image(a,restored,masses);
    if (image.leaf_count() > original.leaf_count()) return {};
    const auto previous = std::make_pair(original.complexity(), original.leaf_count());
    const auto proposed = std::make_pair(image.complexity(), image.leaf_count());
    if (proposed >= previous) return {};
    return image;
}
} // namespace hepcat::construction_detail
