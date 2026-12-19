#pragma once

#include <complex>
#include <string>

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
    long double charge{}, yukawa{}, uv_pole{}, yukawa_over_sm{};
    int colors{};
};

// Read the minimal gauge vertices without requiring a scalar interaction.
long double minimal_vector_charge(const model& sm,const std::string& name,bool gluons);

// The same vertex checks without evaluating a loop. Only charge, Yukawa
// and color are populated in this result.
fermion_result higgs_fermion_couplings(const model& sm, const std::string& name,
                                       long double mh, long double mf);

// For gluons, charge is the color-stripped coupling in units of g_s.
// The weighted amplitude then includes Tr(T^a T^b)/delta^{ab}=1/2.
fermion_result higgs_fermion(const model& sm, const std::string& name,
                             long double mh, long double mf,
                             unsigned order = 48, bool gluons = false);

// Real positive masses in common units, with zero internal width.
fermion_result higgs_top(const model& sm, long double mh, long double mt,
                         unsigned order = 48);

} // namespace sm_loop
} // namespace hepcat
