#pragma once

#include "sm_ew_current.hpp"
#include "sm_open_line.hpp"

namespace hepcat::sm_loop {

// The first two densities are integrated over -1 < z < 1. Integrate
// the third over the same range and 0 < x < 1-4m^2/s. Here x is twice
// the photon energy in units of the parent mass, z the emission angle
// cosine in the fermion pair frame. The symbolic subtraction uses the
// full energy interval. The numerical cutoff can be varied separately.
struct massive_radiation {
    amp_expression single_density, soft_density, remainder_density;
};

struct massive_photon_formula {
    std::string field, boson;
    open_line vertex; // complex coefficients before the decay projection
    amp_expression square; // real photon emission, s13 and s23 exclude m^2
    amp_expression born, single_pole, finite; // Born and virtual interference
    massive_radiation real;
};

// Diagonal scalar or neutral vector with equal, positive pole masses.
// Use an explicit invariant for exchange, including A.+.
// The photon correction already includes both fermion field halves
// and, for a scalar current, the photon part of the pole mass shift.
massive_photon_formula sew_massive_photon(const model&,const std::string& field,
                                         const std::string& boson);

struct massive_photon_result {
    evaluated_line vertex;
    long double born,double_pole,single_pole,finite;
    integrated_photon real;
    long double born_width,inclusive_width; // only Born + photon, no weak or strong terms
};

massive_photon_result evaluate_massive_photon(const massive_photon_formula&,const model&,
                                               ew_inputs,long double cutoff_fraction=1);
long double radiative_square(const massive_photon_formula&,const model&,ew_inputs,
                             long double s13,long double s23);

// Use the same analytic spin average at any open timelike invariant.
// The width entries use sqrt(s) in the two-body phase space.
massive_photon_result evaluate_massive_photon_at(const massive_photon_formula&,const model&,
                                                  long double s,ew_inputs,long double cutoff_fraction=1);
long double radiative_square_at(const massive_photon_formula&,const model&,long double s,
                                ew_inputs,long double s13,long double s23);
inline massive_photon_result evaluate_massive_photon(const massive_photon_formula& f,const model& m) {
    return evaluate_massive_photon(f,m,model_ew_inputs(m));
}
inline massive_photon_result evaluate_massive_photon_at(const massive_photon_formula& f,const model& m,long double s) {
    return evaluate_massive_photon_at(f,m,s,model_ew_inputs(m));
}
} // namespace hepcat::sm_loop
