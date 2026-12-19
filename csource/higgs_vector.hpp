#pragma once
#include <complex>

namespace hepcat {
class model;
namespace sm_loop {

// h -> two photons. Strip the transverse tensor and the common factor
// alpha/(2 pi v). The helicity projections use (a+, b+) = (a-, b-) = 1.
struct vector_result {
    std::complex<long double> form_factor, weighted;
    std::complex<long double> ward1, ward2, opposite, minus_minus;
    long double uv_residual;
    // Coefficients of integral(1/Delta) and integral(x y/Delta) after
    // summing the two orders and the local pair. No matching to a target.
    long double scalar_coefficient, moment_coefficient, large_s_limit;
};

vector_result higgs_vector(const model& sm, long double mh, long double mw,
                           unsigned order = 48);
} // namespace sm_loop
} // namespace hepcat
