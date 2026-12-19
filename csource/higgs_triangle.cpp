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
    detail::quadrature(order, [&](real t, real w) {
        auto sample=[&](real step,real weight,bool inside,real complement) {
            const real z = inside ? root-step : root+step;
            const real distance = s>=4 ? (s/4)*step*(z+root) : (4-s)/4+(s/4)*z*z;
            add_slice(out,weight,complement*(1+z)/4,s,distance,inside);
        };
        const real t4=t*t*t*t, delta=t*t4, weight=w*5*t4/2;
        sample(right*delta,right*weight,false,right*(1-delta));
        if (root==0) return;
        // For light flavors the pole and the endpoint approach each
        // other. Resolve that scale before traversing the long tail.
        real edge=std::min(root,8*right);
        sample(edge*delta,edge*weight,true,right+edge*delta);
        while (edge<root) {
            const real next=std::min(root,8*edge);
            const real step=edge+(next-edge)*t;
            sample(step,(next-edge)*w/2,true,right+step);
            edge=next;
        }
    });
    return out;
}

} // namespace hepcat::sm_loop
