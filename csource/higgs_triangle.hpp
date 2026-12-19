#pragma once

#include <cmath>
#include <complex>
#include <limits>
#include <stdexcept>

namespace hepcat::sm_loop {

// Integrals of 1, x, x^2 and xy divided by 1 - s xy - i0 on the unit
// simplex x,y >= 0, x+y <= 1. By reflection, y and y^2 give x and x^2.
struct triangle_moments {
    std::complex<long double> one{}, x{}, xx{}, xy{};
};

// s = m_h^2 / m^2. Refine the quadrature order to estimate the error.
triangle_moments integrate_triangle(long double s, unsigned order = 48);

namespace detail {
// Gauss-Legendre on [0,1]. Each callback takes a node and its weight.
template<class Fn> void quadrature(unsigned n, Fn sample) {
    using real = long double;
    constexpr real pi = 3.141592653589793238462643383279502884L;
    constexpr real eps = std::numeric_limits<real>::epsilon();
    if (n < 2 || n > 1024) throw std::invalid_argument("Triangle order must be 2 to 1024");
    for (unsigned j=0; j<(n+1)/2; ++j) {
        real x = std::cos(pi*(j+.75L)/(n+.5L)), slope = 0;
        for (unsigned it=0;; ++it) {
            if (it == 64) throw std::runtime_error("Gauss-Legendre root did not converge");
            real a = 1, b = x;
            for (unsigned k=2; k<=n; ++k) {
                const real c = ((2*k-1)*x*b-(k-1)*a)/k;
                a = b;
                b = c;
            }
            slope = n*(a-x*b)/(1-x*x);
            const real dx = b/slope;
            x -= dx;
            if (std::abs(dx) <= 4*eps) break;
        }
        const real w = 1/((1-x*x)*slope*slope);
        sample((1-x)/2, w);
        if (2*j+1 < n) sample((1+x)/2, w);
    }
}

} // namespace detail
} // namespace hepcat::sm_loop
