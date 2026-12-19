#pragma once

#include <complex>
#include <string>

namespace hepcat {
class model;
namespace sm_loop {

struct vacuum_parameters {
    long double scale; // mu, in the same units as the fermion mass
    long double alpha, alpha_s;
    long double mz, mw; // cos(theta_W)=mw/mz
};

// A scalar coefficient. With the QED convention
// the photon exchange correction is -Pi. The bare answer is
// pole*(1/epsilon - Euler + log(4 pi)) + finite, on the upper rim.
// zero_subtracted = finite(p^2)-finite(0). spectral = Im Pi / pi.
struct vacuum_component {
    long double pole{};
    std::complex<long double> finite{}, zero_subtracted{};
    long double spectral{};
};

struct vacuum_result {
    vacuum_component photon, photon_z, gluon;
};

// One closed, charged, massive Dirac species in elementary model 1.
// The neutral mixing entry is for one ordered pair of external currents.
// The gluon entry is per delta^{ab} for a triplet and zero for a lepton.
// No gauge-boson loops or complete electroweak counterterms are included.
vacuum_result fermion_vacuum(const model& sm, const std::string& name,
                            long double mass, long double p2,
                            vacuum_parameters input, unsigned order=96);

// For real p^2=s, these dimension-two coefficients satisfy
// Pi(a,b) = -(a,b) T + (a,p)(b,p) C, with T=s*C-L.
// The zero subtraction here is the difference of finite parts. It
// retains scale dependence for T and is not a pole-mass prescription.
struct weak_vacuum_result {
    vacuum_component transverse, longitudinal;
};

// Include both chiralities of the specified neutral current, or one
// complete charged doublet. Supply zero mass for a model neutrino.
// The charged model rows fix the allowed pairings, e.g. ("b","t").
weak_vacuum_result fermion_zz(const model& sm, const std::string& name,
                              long double mass, long double p2,
                              vacuum_parameters input, unsigned order=96);
weak_vacuum_result fermion_ww(const model& sm, const std::string& down,
                              const std::string& up, long double mass_down,
                              long double mass_up, long double p2,
                              vacuum_parameters input, unsigned order=96);

} // namespace sm_loop
} // namespace hepcat
