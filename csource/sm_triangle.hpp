#pragma once
#include <array>
#include <complex>

namespace hepcat::sm_loop {

// Finite C0 with denominator shifts 0, -p, -q, s = (p-q)^2.
// The last three arguments are squared masses in the same order.
// Includes the timelike boundary value, with C0(0,0,0,m2,m2,m2)=-1/(2*m2).
// A soft or collinear pole requires Laurent coefficients instead.
std::complex<long double> finite_triangle(long double p2,long double s,long double q2,
                                          long double u,long double v,long double w);

// The common line is a photon. The two adjacent squared masses u, v
// equal their respective external invariants. Return the single pole
// and finite coefficient, including their complex boundary values.
std::array<std::complex<long double>,2> soft_current_triangle(
    long double u,long double v,long double w,long double mu);

} // namespace hepcat::sm_loop
