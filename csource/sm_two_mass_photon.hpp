#pragma once
#include "sm_two_mass_photon_kernel.hpp"
#include "sm_ew.hpp"
#include "amp_expression.hpp"

namespace hepcat::sm_loop {

// Born angle is measured between the incoming and outgoing fermions.
// For real radiation x and y are twice the final fermion and antifermion
// products with k. z is the cosine of the incoming fermion to k and phi
// its azimuth about k relative to the final fermion plane.
struct two_mass_evaluator : two_mass_parameters<long double> {
    using terms=pair_photon_terms<long double>;
    long double born(long double cosine) const;
    terms operator()(long double x,long double y,long double z,long double phi) const;
    // Multiply the squared radiation by (x+y)^2 before evaluation.
    terms scaled(long double x,long double y,long double z,long double phi) const;
    terms scaled_at_angle(long double x,long double y,long double z,
                          long double sine,long double phi) const;
};
two_mass_evaluator make_two_mass_photon(const model& sm,const std::string& beam,
                                         const std::string& field,long double s,ew_inputs in);

// LoopS and LoopCosTheta specify the two-body point. For a photon also
// supply LoopX, LoopY and LoopPhi, with LoopCosTheta now relative to k.
struct two_mass_expression {
    amp_expression born,soft_pole; // angular real single pole at Born kinematics
    pair_photon_terms<amp_expression> real;
};
two_mass_expression sew_two_mass_photon(const model& sm,const std::string& beam,
                                         const std::string& field);

} // namespace hepcat::sm_loop
