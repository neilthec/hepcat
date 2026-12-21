#pragma once
#include "sm_open_line.hpp"
#include <array>

namespace hepcat::sm_loop {

// One on-shell fermion pair with a photonic correction and real pole
// mass m. The tree coupling of the insertion and e_f^2/(16 pi^2) are
// stripped. No tree unit is included. Vector and axial are transverse.
// The momentum term multiplies the vector coupling and (p,X) times
// the scalar spin product, with p the incoming fermion momentum.
// For the divergence of the axial current use pseudoscalar instead of
// axial. Both scalar insertions include the mass counterterm.
template<class V> struct pair_vertex_terms {
    V vector,axial,momentum,scalar,pseudoscalar;
};
using pair_vertex=pair_vertex_terms<open_value>;
using pair_vertex_formula=pair_vertex_terms<open_series>;

// Symbolic inputs are LoopM, LoopS and the equal-mass open-line moments.
pair_vertex_formula sew_pair_vertex();
pair_vertex evaluate_pair_vertex(long double m,long double s,long double mu);

namespace pair_detail {
// Same order as virtual_spin::projection::first_moments. Keep the
// independent projected form factors available to diagnostic callers.
std::array<open_value,5> vertex_moments(long double m,long double s,long double mu);
}

} // namespace hepcat::sm_loop
