#include "higgs_triangle.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace hepcat::sm_loop {
namespace {
using real = long double;
using value = std::complex<real>;
constexpr real pi = 3.141592653589793238462643383279502884L;
constexpr real eps = std::numeric_limits<real>::epsilon();

// Gauss-Legendre on [0,1]. Each callback takes a node and its weight.
template<class Fn> void quadrature(unsigned n, Fn sample) {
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

// After setting y=(1-x)u, integrate 1 and u against 1/(1-rho u-i0).
// Carry |1-rho| separately to resolve the logarithm at threshold.
void add_slice(triangle_moments& out, real weight, real product, real s,
               real distance, bool above_cut) {
    const real rho = s*product;
    value j0, j1;
    if (rho < .125L) {
        // Series avoids loss of significance in (j0-1)/rho.
        real power = 1;
        for (unsigned k=0; power>=eps; ++k, power*=rho) j1 += power/(k+2);
        j0 = 1.L + rho*j1;
    } else {
        j0 = value(-std::log(distance), above_cut ? pi : 0)/rho;
        j1 = (j0-1.L)/rho;
    }
    // Fold x and 1-x together. Here product=x(1-x), weight=|dx|.
    out.one += weight*j0;
    out.x   += 2*weight*product*j0;
    out.xx  += weight*product*j0;
    out.xy  += weight*product*j1;
}
} // namespace

triangle_moments integrate_triangle(real s, unsigned order) {
    if (!std::isfinite(s) || s<0)
        throw std::invalid_argument("Triangle requires a finite nonnegative mass ratio squared");
    triangle_moments out;
    // z=|1-2x| folds the two halves of the x interval. Resolve the cut
    // at z=root from both sides, with a fifth power at its logarithmic end.
    const real root = s>4 ? std::sqrt((s-4)/s) : 0;
    const real right = s>4 ? (4/s)/(1+root) : 1; // 1-root
    quadrature(order, [&](real t, real w) {
        const real t4=t*t*t*t, delta=t*t4, weight=w*5*t4/2;
        for (bool inside : {false,true}) {
            if (inside && root==0) continue;
            const real width = inside ? root : right;
            const real step = width*delta;
            const real z = inside ? root-step : root+step;
            const real complement = inside ? right+step : right*(1-delta);
            const real distance = s>=4 ? (s/4)*step*(z+root) : (4-s)/4+(s/4)*z*z;
            add_slice(out,weight*width,complement*(1+z)/4,s,distance,inside);
        }
    });
    return out;
}

} // namespace hepcat::sm_loop
