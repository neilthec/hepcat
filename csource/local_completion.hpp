#pragma once
#include "model.hpp"

namespace hepcat {
class amplitude;
namespace local_completion_detail {
// Return the supplementary block to sew with massive-exchange trees. It can
// contain independently reconstructed physical massless-vector exchange poles.
std::optional<amp_expression> lower_block(const model &vertices, const model &lower, const model &effective,
                                          const std::vector<std::string> &particles, std::size_t workers);
}
// Fit local lower-point remainders against the supplied on-shell amplitude
// table and restore any missing physical vector exchanges. The target multiplicity is never read.
std::optional<amp_expression> reconstruct_local_blocks(amplitude &, const model &vertices, const model &lower,
                                                       std::size_t workers);
} // namespace hepcat
