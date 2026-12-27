#pragma once

#include <algorithm>
#include <cmath>

namespace hepcat::sm_loop {
struct angular_sample {
    long double cosine;
    long double jacobian;
};

// A change of variable for an integral with |cos(theta)| < cut < 1.
// Its density is proportional to 1/(1-z)^2 + 1/(1+z)^2.  Inverting
// z/(1-z^2) = u cut/(1-cut^2) in this form is regular at u = 0.
inline angular_sample pole_sample(long double u, long double cut) {
    const auto b = cut / ((1-cut)*(1+cut));
    const auto x = 2*b*std::clamp(u,-1.L,1.L);
    const auto r = std::hypot(1.L,x);
    return {x/(1+r), 2*b/(r*(1+r))};
}
} // namespace hepcat::sm_loop
