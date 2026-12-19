#pragma once

#include <array>
#include <complex>
#include "model.hpp"

namespace hepcat::qed_loop {

// One massive charged species. All inputs carrying mass dimension use the
// same units. Continue the four-fermion tree pairing unchanged between
// open spinor ends. This fixes a convention for the off-shell electron.
using real = long double;
using value = std::complex<real>;
enum class method { sewing, dispersion };
// Both schemes integrate in D = 4 - 2 epsilon. Conventional spin counting
// is implemented by the finite conversion from the UV pole.
enum class spin_scheme { dimensional_reduction, conventional };

struct parameters {
    real mass;
    real charge;
    real photon_mass; // positive infrared regulator, required for the pole residue
    real pv_mass;     // greater than both masses
    real scale;       // dimensional regularization scale mu
};

struct coefficients {
    // Sigma has like ends m B and unlike ends p A. A, B and Pi include
    // e^2/(16 pi^2). The photon exchange correction is -Pi.
    value A, B, Pi;
};
struct dimensional_result {
    // Each bare coefficient = pole * (1/epsilon - Euler + log(4 pi)) + finite.
    coefficients pole, finite;
    coefficients on_shell;
    real mass_shift_pole, mass_shift_finite;
    real delta2_pole, delta2_finite, delta3_pole, delta3_finite;
};
struct result {
    dimensional_result dimensional;
    coefficients regulated; // finite Pauli-Villars masses, before on-shell subtraction
    coefficients pv_subtracted; // after on-shell subtraction, still at finite PV mass
    coefficients on_shell;  // PV subtraction with the heavy masses removed
    real mass_shift;        // m0 = m - mass_shift, at finite regulator masses
    real delta2, delta3;    // Z_i = 1 + delta_i, at finite regulator masses
};

// Match the minimal chiral emission factors and the two charged-current
// pairings independently. No higher amplitudes or reference model required.
class two_point {
  public:
    two_point(const model& cubic, const model& catalog, parameters p);
    // p_squared is real. Values on cuts are upper-rim boundary values.
    result evaluate(real p_squared, method route,
                    spin_scheme scheme = spin_scheme::dimensional_reduction) const;
    // Imaginary parts divided by pi before introducing the UV regulators.
    // The electron still has the specified infrared regulator.
    coefficients cut(real p_squared) const;
  private:
    parameters p_;
    std::array<real,3> sewn_; // momentum, mass, photon projections
    std::array<real,4> cut_weights_; // independently opened s12 pairing
};

} // namespace hepcat::qed_loop
