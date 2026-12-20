#pragma once

#include "loop_integral.hpp"
#include "reduce.hpp"

namespace hepcat::loop_sewing::integral {

// Each nonzero result is LoopSimplex[n,density], with sum LoopX[i] = 1.
// No unit-cube Jacobian, coupling or common loop prefactor is included.
// The two entries multiply Delta_UV and 1, respectively.
struct symbolic_result {
    Id uv, finite;
};

// See moment_integral for normalization. Keys give powers of the four
// entries of the unshifted momentum dyad, followed by t and epsilon.
// All coefficients, shifts and squared scales belong to the same arena.
// Requires an IR-finite integral. The upper-rim prescription is F-i0.
symbolic_result symbolic_moment(Algebra& a, const std::map<powers,Id>& numerator,
    const std::vector<std::array<Id,4>>& shifts, const std::vector<Id>& mass_squared,
    Id scale_squared);

} // namespace hepcat::loop_sewing::integral
