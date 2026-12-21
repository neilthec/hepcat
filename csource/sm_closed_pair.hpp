#pragma once
#include "sm_decay_current.hpp"

namespace hepcat::sm_loop {

// Analytic continuation of an on-shell scalar or Z and an equal-mass
// charged fermion pair. A single matching final color is understood.
// Real pole masses with 0 < M < 2m. No spin average, absolute square,
// real emission or phase space is associated with this continuation.
struct closed_pair_formula {
    std::string parent, field;
    massive_current_formula ew;
    std::optional<open_line> qcd;
};
closed_pair_formula sew_closed_pair(const model&,const std::string& parent,
                                   const std::string& field);

decay_current_expression closed_pair_helicity(const closed_pair_formula&,const model&,
                                               int first,int second);
struct closed_pair_spin {
    int first, second; // twice outgoing spin along each continued momentum
    ct_value ew, qcd;  // only ew.tree contains the common Born coefficient
};
struct continued_vertex_result {
    std::vector<closed_pair_spin> helicities;
};
continued_vertex_result evaluate_closed_pair(const closed_pair_formula&,const model&);
continued_vertex_result evaluate_closed_pair(const closed_pair_formula&,const model&,
                                        ew_inputs,long double alpha_s);

namespace closed_pair_detail {
// Analytically contract the two external spinors before rotating the
// quantization axis. f=sqrt(E+k), g=m/f, so f^2=E+k, g^2=E-k, fg=m.
// For the dual spinor continue f and g themselves, never their complex
// conjugates. k is positive imaginary for s+i0 below the pair threshold.
template<class X> X project(bool scalar,int h,int j,X m,X E,X k,X root_two,
                            X L,X R,X Lp,X Rp) {
    const auto u=E+h*k, v=E-h*k;
    if (scalar) return h==j ? u*L-v*R : X{};
    if (h!=j) return root_two*(v*L+u*R);
    return h*m*(L+R)-k*(u*Lp-v*Rp);
}
} // namespace closed_pair_detail
} // namespace hepcat::sm_loop
