#pragma once
#include "amp_expression.hpp"

namespace hepcat::sm_loop {
// Equal or unequal masses on an open fermion line. All momenta outgoing,
// s=(p+r+k)^2, p^2=m^2, r^2=M^2, k^2=0, x=2(p,k), y=2(r,k).
// Spin sums include the three physical spin states of the massive vector.
// No couplings, colors, spin averages or crossing sign have been applied.
struct real_transition_weights {
    long double vector, axial;
};
struct real_transition_formula {
    amp_expression vector, axial;
};
real_transition_weights real_transition(long double s, long double m, long double M,
                                        long double x, long double y);
real_transition_weights real_transition_born(long double s, long double m, long double M);
real_transition_weights real_transition_remainder(long double s, long double m, long double M,
                                                  long double x, long double y);
// T = integral from -1 to 1 of (x+y)^2/(xy) dz with the chosen angular map.
real_transition_weights angular_transition_remainder(long double s, long double m,
                                                     long double M, long double T);
real_transition_formula symbolic_real_transition();
} // namespace hepcat::sm_loop
