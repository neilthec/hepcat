#pragma once

#include "qed_loop.hpp"

namespace hepcat::qed_loop {

// Unlike ends carry p A, like ends m B. Pi multiplies the transverse
// photon product. The exchange insertion carries the opposite sign.
struct symbolic_coefficients {
    amp_expression A, B, Pi;
};

struct symbolic_term {
    value uv{}, ir{}, finite{};
};

// Expand a single projected formula, keeping Delta_UV and Delta_IR
// separate. For a massless photon the on-shell slope has an IR pole.
symbolic_term evaluate_two_point(const amp_expression&, const model& cubic,
                                 parameters, real s);

struct two_point_formula {
    symbolic_coefficients bare, on_shell;
    amp_expression mass_shift, delta2, delta3;
    symbolic_coefficients regulated, pv_subtracted;
    amp_expression pv_mass_shift, pv_delta2, pv_delta3;
    model cubic;

    // These two legacy result types use a positive photon regulator.
    // The first path does not require a Pauli-Villars mass.
    dimensional_result evaluate(parameters, real s) const;
    result evaluate_regulated(parameters, real s) const;
};

// Build the exact expressions before assigning a mass, charge or kinematics.
two_point_formula sew_two_point(const model& cubic,
    spin_scheme scheme = spin_scheme::dimensional_reduction);

// On-shell electron projection of the proper vertex, with charge
// subtraction at s=0. These are densities for dx dy on x+y <= 1.
// LoopX[1], LoopX[2], LoopX[3] are x, y and z=1-x-y respectively.
struct form_factor_formula {
    amp_expression F1_minus_one, F2;
    model cubic;
    // Real parameter triangle below the pair threshold. Compare
    // successive orders to check convergence of the integral.
    std::array<value,2> sample(parameters, real s, real x, real y) const;
    std::array<value,2> integrate(parameters, real s, unsigned order) const;
};
form_factor_formula sew_form_factors(const model& cubic);

} // namespace hepcat::qed_loop
