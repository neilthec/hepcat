#pragma once
#include "sm_vacuum.hpp"

namespace hepcat::sm_loop {
// Laurent coefficients in the Catani-Seymour convention, after removing
// (4 pi)^eps / Gamma(1-eps) and alpha_s C_F/(2 pi), relative to Born.
struct current_terms {
    long double double_pole, single_pole, finite;
};

struct inclusive_current {
    current_terms interference, integrated_dipoles;
    long double real_remainder, born, squared, width;
};

// Coefficients of the two-component cut before the scale factor.
current_terms current_projection();

// Timelike virtual interference. log_ratio is log(mu^2/s).
current_terms massless_vertex(long double log_ratio);

// Light-flavor, massless limit. Same name twice for Z, down then up for W.
// Includes the initial average and final color sum. No cuts or exclusive
// events. scale is the subtraction scale mu.
inclusive_current quark_current(const model& sm,const std::string& down,
                                const std::string& up,vacuum_parameters input);

// Finite massless three-body density after both final-state dipoles.
// x1 and x2 are twice the energies divided by the parent mass.
long double subtracted_current(long double x1,long double x2);
} // namespace hepcat::sm_loop

// Spin-averaged, color-summed three-particle weight. x1 and x2 are
// 2E/M in the parent rest frame. Born includes the spin average.
// 0: inclusive real minus dipoles. 1: resolved real above min(sij/M²)=cut.
// 2: real below the cut minus the dipoles over the entire phase space.
// The inclusive remainder ignores the cut. The veto requires a positive cut.
extern "C" double hepcat_current_real(double x1,double x2,double born,double mass,
                                     double alpha_s,double cut,int piece);
