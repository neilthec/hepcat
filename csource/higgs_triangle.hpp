#pragma once

#include <complex>

namespace hepcat::sm_loop {

// Integrals of 1, x, x^2 and xy divided by 1 - s xy - i0 on the unit
// simplex x,y >= 0, x+y <= 1. By reflection, y and y^2 give x and x^2.
struct triangle_moments {
    std::complex<long double> one{}, x{}, xx{}, xy{};
};

// s = m_h^2 / m^2. Refine the quadrature order to estimate the error.
triangle_moments integrate_triangle(long double s, unsigned order = 48);

} // namespace hepcat::sm_loop
