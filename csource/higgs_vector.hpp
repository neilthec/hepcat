#pragma once
#include <complex>
#include "reduce.hpp"

namespace hepcat {
class model;
namespace sm_loop {
std::pair<Id,Id> vector_density(const model&,Algebra&,bool za,Id t,Id r);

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

struct zgamma_vector_result {
    std::complex<long double> form_factor, weighted, minus_minus, opposite,
                              longitudinal, ward_photon, ward_vector;
    long double uv_residual, scalar_coefficient, moment_coefficient, large_s_limit;
};

// The first leg is a photon. Fix cos(theta_W) = mw/mz and strip the
// same alpha/(2 pi v) as in the two-photon amplitude.
zgamma_vector_result higgs_zgamma_vector(const model& sm, long double mh,
                                         long double mz, long double mw,
                                         unsigned order = 96);
} // namespace sm_loop
} // namespace hepcat
