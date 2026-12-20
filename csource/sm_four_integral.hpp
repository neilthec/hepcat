#pragma once
#include <complex>
#include <array>

namespace hepcat::sm_loop {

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
