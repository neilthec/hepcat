#pragma once
#include "amp_expression.hpp"
#include "loop_integral.hpp"
#include "sm_current.hpp"
#include <functional>
#include <optional>
#include <utility>
#include <vector>

namespace hepcat::sm_loop::dipoles {
using loop_sewing::integral::complex;
using loop_sewing::integral::dyad;
using loop_sewing::integral::real;

// Massless final-state QCD with a colorless source. Supply only the colored
// legs, in outgoing physical kinematics. Omitted spectators are unchanged.
enum class parton { quark, antiquark, gluon };
enum class splitting { qg, gg, qqbar };
struct leg {
    parton type;
    unsigned flavor; // Same label for a flavor and its antiflavor. Ignored for gluons.
    dyad p;
};
struct pair {
    unsigned i,k; // zero-based i<k
    real invariant, color; // s_ik, <M|T_i.T_k|M>, signed and including the Born weight
};

// The returned parent replaces i, the spectator replaces k and j disappears.
// In the quark kernel i must be the (anti)quark. The polarization is a
// transverse unit linear polarization in the plane of the splitting.
struct mapping {
    dyad parent, spectator, polarization;
    real sij, y, zi, zj;
};
mapping map(const dyad& i, const dyad& j, const dyad& k);

// Polarization dyads must be the ones contracted into the two helicity
// amplitudes. mixed = <M_+|T_parent.T_k|M_->, including the complex phase.
real linear_color(const mapping&, const dyad& plus, const dyad& minus,
                  real color, complex mixed);

// Signed local counterterm to subtract from the real squared amplitude,
// including alpha_s. Both correlations are evaluated on the mapped Born
// event. For gluon parents supply the linear polarization weight as well.
real local(splitting, const mapping&, real alpha_s, real color,
           std::optional<real> linear = std::nullopt, unsigned nc = 3);
struct channel {
    unsigned i,j,k;
    splitting type;
    mapping momenta;
    std::vector<leg> reduced; // parent and spectator positions ii,kk in this vector
    unsigned ii,kk;
};
using correlations = std::pair<real,std::optional<real>>;
using born_evaluator = std::function<correlations(const channel&)>;
real subtractor(const std::vector<leg>&, real alpha_s, const born_evaluator&,
                unsigned nc = 3);

// In units alpha_s/(2 pi), with (4 pi)^eps/Gamma(1-eps) removed. The
// integrated insertion includes the finite part. virtual_poles is only the
// predicted interference poles, with no prediction of the finite remainder.
current_terms integrated(const std::vector<parton>&, const std::vector<pair>&,
                         real born, real mu2, unsigned nf=5, unsigned nc=3);
current_terms virtual_poles(const std::vector<parton>&, const std::vector<pair>&,
                            real born, real mu2, unsigned nf=5, unsigned nc=3);

// Exact coefficients before specifying the momenta or the Born correlations.
// B12 and s12 refer to the first and second colored legs. mu2 is a squared scale.
struct symbolic_terms {
    amp_expression double_pole, single_pole, finite;
};
symbolic_terms integrated_formula(const std::vector<parton>&,
                                  unsigned nf=5, unsigned nc=3);
amp_expression local_formula(splitting, unsigned nc=3);
} // namespace hepcat::sm_loop::dipoles
