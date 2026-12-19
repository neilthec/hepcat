#pragma once
#include "qed_nlo_matrix.hpp"
#include <memory>
#include <string>

namespace hepcat::qed_nlo {
// Physical momenta in the incoming centre of mass. The unit of mass is
// arbitrary and the same unit must be used for the momenta and sqrt(s).
struct settings {
    std::string legs;              // physical order, beams first, 4 to 7 legs
    double mass=1.0, roots=2.5, inverse_alpha=137.035999084;
    double max_abs_cos=1.0;         // all final charged legs, including real emission
    double profile=0.5;            // soft subtraction range as a fraction of Emax
    // At higher multiplicity require at least the Born photon count
    // above this fraction of the available kinetic energy in the CM.
    double photon_fraction=0.10;
};
enum class term { born, two_body, real_subtracted, virtual_subtracted,
                  born_integrated, finite_virtual };
struct diagnostics {
    int nodes=0;
    double interpolation_error=0, pole_error=0;
};
// Rates include a spin average and final-state symmetry, without flux
// or phase space. Use a separate process per integration worker (COLLIER).
class integrand {
    struct impl;
    std::unique_ptr<impl> data_;
public:
    integrand(const std::string& models_dir,settings);
    ~integrand();
    integrand(integrand&&) noexcept;
    integrand& operator=(integrand&&) noexcept;
    double operator()(term,const event&) const;
    double direct_two_body(term,const event&) const;
    diagnostics checks() const;
};
}

// Single active channel per integration process. Initialize before use.
// Mode 0 = Born, 1 = Born, soft and virtual, 2 = real minus subtraction, 3 = soft and virtual
// only. Supply four contiguous doubles (E,px,py,pz) for each leg,
// legs.size()+1 in mode 2 and legs.size() otherwise. Modes 4 and 5 split
// the total Born plus integrated soft and finite virtual terms, respectively.
// On failure inspect the message
// immediately. Initialization returns nonzero, weights return NaN.
extern "C" {
int hepcat_nlo_init(const char* models_dir,const char* legs,double mass,
                    double roots,double inverse_alpha,double angle_cut,double profile);
double hepcat_nlo_weight(int mode,const double* p);
const char* hepcat_nlo_error();
}
