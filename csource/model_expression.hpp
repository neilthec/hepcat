#pragma once
#include "reduce.hpp"
#include <string_view>

namespace hepcat::model_detail {
// Map external slots, including color labels and composite momenta. Model parameters and dummy indices are local.
Id relabel_external(Algebra&, Id, const std::vector<Id>& labels);
// The mass list is indexed by vertex-local slot. An empty list reads scalar
// expressions with no compact spinor or propagator notation.
Id parse_expression(Algebra& arena, std::string_view text, Id scope, const std::vector<bool>& massive = {},
                    bool feynman = false);
} // namespace hepcat::model_detail
