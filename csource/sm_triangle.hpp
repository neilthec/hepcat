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

// Integrals of 1, x, y, x*x, x*y, y*y times -1/(Delta-i0), in that
// order. The parameters x,y multiply the denominators shifted by
// -p,-q. With the opposite shift convention reverse the odd moments.
using triangle_moments=std::array<std::complex<long double>,6>;
triangle_moments finite_triangle_moments(long double p2,long double s,long double q2,
                                         long double u,long double v,long double w);

// The common line is a photon. The two adjacent squared masses u, v
// equal their respective external invariants. Return the single pole
// and finite coefficient, including their complex boundary values.
std::array<std::complex<long double>,2> soft_current_triangle(
    long double u,long double v,long double w,long double mu);

// The same six moments for a soft triangle. A massless line at
// any corner is allowed. The adjacent masses must be nonzero.
// The first array contains the IR residues, the second the finite parts.
std::array<triangle_moments,2> soft_triangle_moments(
    long double p2,long double s,long double q2,
    long double u,long double v,long double w,long double mu);

} // namespace hepcat::sm_loop
