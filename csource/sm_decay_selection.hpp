#pragma once
#include "amp_expression.hpp"
#include <cstddef>
#include <optional>
#include <string>
#include <vector>

namespace hepcat {
class model;

namespace sm_loop {
enum class decay_rule { allowed, angular_momentum, identical_bosons };

struct decay_spin {
    int first, second; // twice the physical outgoing helicities
    decay_rule rule;
};

struct decay_selection {
    std::vector<decay_spin> states;
    std::size_t products = 0; // proper products before projection
    std::optional<amp_expression> zero; // present only if every spin is excluded
};

// Physical one-to-two decay with a massive on-shell parent. Use the
// outgoing particle names for the daughters and A or G for all helicities.
// The mass order in zero is parent, first, second. A surviving state
// requires a calculation and is not asserted to have nonzero amplitude.
decay_selection select_decay(const model&, const std::string& parent,
                             const std::string& first, const std::string& second);
} // namespace sm_loop
} // namespace hepcat
