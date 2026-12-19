#pragma once

#include <complex>

namespace hepcat::sm_loop {

// Integrals over x,y >= 0, x+y <= 1 with the denominator
// 1 - s*x*y - z*y*(1-x-y) - i0. yz denotes y*(1-x-y).
struct zgamma_moments {
    std::complex<long double> one{}, xy{}, yz{}, y{}, yy{}, x{}, xx{};
};

// s = mh^2/m^2, z = mz^2/m^2 for the mass m circulating in the loop.
zgamma_moments integrate_zgamma(long double s, long double z, unsigned order=96);

} // namespace hepcat::sm_loop
