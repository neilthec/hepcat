#pragma once

#include <complex>
#include <string>

namespace hepcat {
class model;

namespace sm_loop {

// The same common alpha/(2 pi v) and transverse tensor as in h -> gamma gamma.
// weighted includes the charge, Z vector coupling in units of e, color and
// Yukawa normalization. The helicity and Ward checks have the couplings stripped.
struct zgamma_fermion_result {
    std::complex<long double> form_factor{}, weighted{}, minus_minus{}, opposite{},
                              longitudinal{}, ward_photon{}, ward_vector{};
    long double axial_residual{}, uv_pole{}, charge{}, vector_charge{}, axial_charge{},
                yukawa_over_sm{};
    int colors{};
};

// Neutral couplings only. The returned loop-dependent fields remain zero.
zgamma_fermion_result neutral_current(const model& sm,const std::string& name,
                                      long double mz,long double mw);

// Ordered SM fermion name (e.g. "t"), positive real masses, mh > mz > mw.
// The weak angle is fixed by mw/mz. No internal width is introduced.
zgamma_fermion_result higgs_zgamma_fermion(const model& sm, const std::string& name,
                                           long double mh, long double mz, long double mw,
                                           long double mf, unsigned order=96);

} // namespace sm_loop
} // namespace hepcat
