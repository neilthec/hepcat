#pragma once
#include "sm_two_mass_photon.hpp"
#include "sm_ew_current.hpp"

namespace hepcat::sm_loop {

// The soft pole remains until the virtual correction with the SAME masses
// is added. The real integral by itself is not a physical cross section.
struct pair_radiation_rate {
    long double born;
    integrated_photon initial,final,interference,real;
    pair_photon_terms<long double> remainder; // after subtracting w=0 over the full interval
};
// Absolute coefficients of the real soft pole at fixed Born angle, with
// the same normalization as two_mass_evaluator::born. No flux included.
pair_photon_terms<long double> pair_soft_pole(const two_mass_evaluator&,long double cosine);
// Integrate photon phase space. mu in GeV, output in GeV^-2.
pair_radiation_rate integrate_pair_radiation(const two_mass_evaluator&,long double mu,
                                             unsigned order=32,long double min_pair_mass=0);
} // namespace hepcat::sm_loop
