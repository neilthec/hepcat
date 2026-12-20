#pragma once

#include "amp_expression.hpp"

namespace hepcat::sm_loop {
// Singlet current -> equal-mass fermion pair + massless vector.
// Spin sums include the initial current average (1/3 for vector and axial).
// Multiply the appropriate entries by squared current couplings and, for
// gluon emission from a quark, by Nc*CF*4*pi*alpha_s.
struct real_pair_weights {
    long double scalar, vector, axial;
};
struct real_pair_formula {
    amp_expression scalar, vector, axial;
};

// s is the total invariant, s13 and s23 are twice the products with the
// emitted momentum, excluding the fermion mass squared.
real_pair_weights real_pair(long double s, long double mass, long double s13, long double s23);
// Return just F_J/(s13*s23) after extracting the eikonal term. This remains
// finite in a fixed direction as the emitted energy goes to zero.
real_pair_weights real_pair_remainder(long double s, long double mass,
                                      long double s13, long double s23);
// Pass the integrated moment of (x+y)^2/(xy) directly for very light flavors.
real_pair_weights angular_pair_moment(long double s,long double mass,long double moment);
// Integral of the remainder over -1 <= z <= 1 for s13:s23 = (1-v*z):(1+v*z).
// v is the velocity in the pair rest frame. The collinear endpoint v=1 is singular.
real_pair_weights angular_remainder(long double s, long double mass, long double v);
// The exact expressions use LoopS, m, s13 and s23 with the same convention.
real_pair_formula symbolic_real_pair();
} // namespace hepcat::sm_loop
