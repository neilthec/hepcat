#pragma once

#include <complex>

namespace hepcat {
class model;

namespace sm_loop {

// Unit-charge, unit-color form factor for the ++ helicities and the
// corresponding --, +-, and photon-momentum substitutions. The phase
// convention has equal-helicity polarization product +1. The physical
// contribution includes N_c Q^2 y v / m, read from the elementary model.
struct fermion_result {
    std::complex<long double> form_factor{}, weighted{}, ward1{}, ward2{},
                              opposite{}, minus_minus{};
    long double charge{}, yukawa{}, uv_pole{};
    int colors{};
};

// Real positive masses in common units, with zero internal width.
fermion_result higgs_top(const model& sm, long double mh, long double mt,
                         unsigned order = 48);

} // namespace sm_loop
} // namespace hepcat
