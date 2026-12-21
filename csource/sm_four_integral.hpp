#pragma once
#include <complex>
#include <array>

namespace hepcat::sm_loop {

// Finite part of C00(0,s,0,u,v,b) with UV coefficient 1/4. No
// inverse external invariant is needed, even at zero transfer.
std::complex<long double> null_triangle_metric(long double s,long double u,long double v,
                                                long double b,long double mu);

// d*(D0+D1+D3+D13)-2 D00. The first and third chords are -p
// and P, with 2(p,P)=d. Return double pole, single pole and finite.
std::array<std::complex<long double>,3> null_mixed_box(long double s,long double d,
        long double u,long double v,long double b,long double mu);

// Scalar D0 with four massless external legs. In cyclic order the
// internal squared masses are u, 0, v, b. The invariant between u
// and v is s, the other diagonal is t. u and v must be positive.
std::complex<long double> finite_massless_box(long double s,long double t,
                                             long double u,long double v);
std::complex<long double> finite_massless_box(long double s,long double t,
                                             long double u,long double v,long double b);

// Cyclic squared masses 0, 0, v, 0 with v>=0. The v=0 branch uses
// the fully massless Laurent expansion, with both diagonals nonzero.
// Coefficients of 1/epsilon^2, 1/epsilon and the finite term with
// (4 pi)^epsilon/Gamma(1-epsilon) stripped. mu is the unsquared scale.
std::array<std::complex<long double>,3> soft_massless_box(long double s,long double t,
                                                         long double v,long double mu);
} // namespace hepcat::sm_loop
