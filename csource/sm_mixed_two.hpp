#pragma once

#include "amp_expression.hpp"

namespace hepcat {
class model;
namespace sm_loop {

// Amputated mixed two-point product in the elementary SM. For a vector
// and a scalar the coefficient of the unrestricted longitudinal product
// is zero, including its finite part. A lone adjoint has zero color trace.
// Counts refer to products before these cancellations, not to helicities.
struct mixed_two_formula {
    amp_expression uv, finite;
    std::size_t products=0, vector_pairs=0, fermion_pairs=0, color_traces=0;
};

// Accept A or G with either helicity or with no suffix. Reject channels
// not covered by the spinor reflection or single-generator trace proof.
mixed_two_formula sew_mixed_two(const model&,const std::string& a,const std::string& b);

} // namespace sm_loop
} // namespace hepcat
