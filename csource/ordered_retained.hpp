#pragma once
#include "pole_fit.hpp"

namespace hepcat {
enum class retained_basis { sewn, expanded, regular_remainders };

// Construct progressively within the span of admissible terms of sewn amplitudes.
// Return no proposal if the sampled deficit lies outside that span.
std::optional<Id> fit_ordered_retained(Algebra &, const std::vector<pole_fit::cut> &, const std::vector<int> &,
                                       const std::vector<int> &, retained_basis basis, pole_fit::parameter_grid &,
                                       const pole_fit::samples &, const pole_fit::samples &,
                                       factorization_report &);
} // namespace hepcat
