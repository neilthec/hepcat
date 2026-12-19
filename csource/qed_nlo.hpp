#pragma once
#include "qed_nlo_matrix.hpp"
#include <memory>
#include <string>

namespace hepcat::qed_nlo {
// Physical momenta in the incoming centre of mass. The unit of mass is
// arbitrary and the same unit must be used for the momenta and sqrt(s).
struct settings {
    std::string legs;              // aaeE, eEaa, eaea, eeee, eEeE or aaaa
    double mass=1.0, roots=2.5, inverse_alpha=137.035999084;
    double max_abs_cos=1.0;         // both final charged legs, including real emission
    double profile=0.5;            // soft subtraction range as a fraction of Emax
};
enum class term { born, two_body, real_subtracted, virtual_subtracted };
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
// Mode 0 = Born, 1 = two body, 2 = real minus subtraction, 3 = two body
// minus Born. Supply four contiguous doubles (E,px,py,pz) for each leg,
// five legs in mode 2 and four otherwise. On failure inspect the message
// immediately. Initialization returns nonzero, weights return NaN.
extern "C" {
int hepcat_nlo_init(const char* models_dir,const char* legs,double mass,
                    double roots,double inverse_alpha,double angle_cut,double profile);
double hepcat_nlo_weight(int mode,const double* p);
const char* hepcat_nlo_error();
}
