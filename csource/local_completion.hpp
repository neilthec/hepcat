#pragma once
#include "model.hpp"

namespace hepcat {
class amplitude;
// Fit local lower-point remainders against the supplied on-shell amplitude
// table and sew them as polynomials. The target multiplicity is never read.
std::optional<amp_expression> reconstruct_local_blocks(amplitude &, const model &vertices, const model &lower,
                                                       std::size_t workers);
} // namespace hepcat
