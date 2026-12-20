#pragma once

#include "amp_expression.hpp"
#include <complex>
#include <vector>

namespace hepcat {
class model;
namespace sm_loop {

// Parent helicities (+,-). The two diagonal entries agree for massless
// vector couplings. phase = exp(i phi) is the phase of the relative
// transverse spinor bracket in a common frame.
struct gluon_density {
    long double diagonal;
    std::complex<long double> plus_minus;
};
struct gluon_cut {
    gluon_density gg, qqbar; // no Bose factor, one massless flavor
};
gluon_cut transverse_gluon_cut(long double z, std::complex<long double> phase,
                                unsigned nc=3);

// Soft-subtracted inclusive moment at D=4-2 epsilon, coupling stripped.
// The zeroth and first moments multiply 1 and epsilon respectively.
// This projection fixes coupling running, not the gluon field convention.
struct gluon_moments {
    long double zeroth, first;
    long double beta0() const { return -2*zeroth; }
};
gluon_moments integrated_gluon_cut(unsigned nf, unsigned nc=3);
struct gluon_cut_formula {
    amp_expression gg, gg_flip, qqbar, qqbar_flip;
    amp_expression subtracted, zeroth, first, beta0, relative_coupling_uv;
};
// Check the elementary spinor interactions. Keep CA, TR and nf symbolic.
// The off-diagonal elements include the spinor phase rho = exp(2 i phi).
gluon_cut_formula symbolic_gluon_cut(const model& elementary);

enum class color_leg { fundamental, adjoint };
struct color_exchange {
    unsigned i,j; // zero based, one entry for every unordered colored pair
    long double invariant; // signed 2 p_i.p_j with all momenta incoming
    std::complex<long double> correlated; // T_i.T_j applied to the Born amplitude
};
struct virtual_poles {
    std::complex<long double> double_pole, single_pole;
};
struct virtual_pole_formula {
    amp_expression double_pole, single_pole;
};

// Renormalized one-loop amplitude poles with alpha_s/(2 pi) and
// (4 pi)^epsilon/Gamma(1-epsilon) stripped. For the interference supply
// <B|T_i.T_j|B> and take twice the real part after summing the pairs.
// Symbolic indices start at 1. The signed logarithm uses -s_ij-i0.
virtual_poles massless_virtual_poles(const std::vector<color_leg>&,
                                    const std::vector<color_exchange>&,
                                    long double mu2, unsigned nf, unsigned nc=3);
virtual_pole_formula symbolic_massless_virtual_poles(const std::vector<color_leg>&);


// SU(3) massless fundamental flavors. The square sums colors at fixed
// helicity. No initial-state averages or final symmetry factors.
struct gluon_scattering {
    amp_expression color, amplitude;
    long double color_norm, primitive_square;
    long double square(long double alpha_s) const;
};
gluon_scattering sew_gluon_scattering(const model&,unsigned massless_flavors,int h=1);

} // namespace sm_loop
} // namespace hepcat
