#pragma once

#include <complex>
#include <vector>

namespace hepcat::sm_loop {

// Optional hepcat_qed_nlo backend for finite equal-mass C0 and D0.
// Supply the external squares in cyclic order, then s12 and s23 for D0.
// The argument m2 is the positive squared mass on every internal line.
std::complex<long double> collier_scalar_master(
    const std::vector<long double>& invariants, long double m2);

} // namespace hepcat::sm_loop
