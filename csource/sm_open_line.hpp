#pragma once
#include "amp_expression.hpp"
#include "sm_fermion_loop.hpp"

namespace hepcat::sm_loop {

// One massless vector joining the two ends of a color singlet current.
// Decompose the transverse insertion into the sum and difference of the
// two chiral ends and the scalar weighted by (p,a). A scalar current uses
// only the first coefficient. Strip g_exchange^2 C/(16 pi^2) and the
// corresponding tree coupling. Unequal masses allow a fourth coefficient.
struct open_series {
    amp_expression uv, double_pole, single_pole, finite;
};
struct open_line {
    bool scalar, massless;
    unsigned colors;
    amp_expression mass, other_mass, primary_coupling, axial_coupling, loop_factor;
    open_series primary, axial, momentum, axial_momentum;
};
open_line sew_open_line(const model&,const std::string& fermion,
                        const std::string& current,
                        fermion_sector exchange=fermion_sector::qcd,
                        bool massless=false);

// Flavor-changing color singlet. Order the outgoing fermion first,
// then the incoming fermion (or the species of the outgoing antiparticle).
open_line sew_open_line(const model&,const std::string& left,const std::string& right,
                        const std::string& current,bool massless=false);

struct open_value {
    std::complex<long double> uv, double_pole, single_pole, finite;
};
struct evaluated_line {
    bool scalar;
    unsigned colors;
    long double s;
    long double mass, other_mass, primary_coupling, axial_coupling, loop_factor;
    open_value primary, axial, momentum, axial_momentum;
};
evaluated_line evaluate_open_line(const open_line&,const model&,long double s,
                                  ew_inputs,long double alpha_s);

// Singlet pair in its rest frame, x = cosine of the emission angle.
// The local soft factor is W/E_g^2 before multiplying g^2 C and Born.
// The integrated coefficients multiply alpha C/(2 pi) times Born.
// The cutoff-dependent finite term needs the hard real remainder.
long double soft_pair_weight(long double beta,long double x);
struct soft_integral { long double single_pole, finite; };
// Nonnegative rapidities on opposite sides of the photon integration frame.
soft_integral integrated_soft_rapidity(long double y1,long double y2,long double cutoff,long double mu);
soft_integral integrated_soft_pair(long double beta,long double cutoff,long double mu);


// Normalized to one interference, i.e. the virtual result is
// 2*loop_factor*born*Re(ratio). The axial end is (gL-gR)/2.
struct line_interference { long double born; open_value ratio; };
line_interference decay_projection(const evaluated_line&);
// A transverse current decaying to a pair, or a fermion decaying
// to the other fermion and the vector when incoming_fermion is true.
line_interference transition_projection(const evaluated_line&,bool incoming_fermion);
// Each exchange contains the two unpolarized incoming chiral couplings
// times the respective vector/axial output couplings and s/(s-M^2).
struct current_exchange { long double left, right, vector, axial, weight; };
line_interference annihilation_projection(const evaluated_line&,long double cosine,
                                          const std::vector<current_exchange>&);


// Inclusive singlet decay to an equal-mass pair, optionally radiating
// one massless vector. Components are in units of Born times twice
// loop_factor. The two widths use distinguishable daughters.
struct pair_rate {
    long double born_width, virtual_finite, soft_finite, real_remainder, width;
};
pair_rate inclusive_pair(const open_line&,const model&,long double s,ew_inputs,
                         long double alpha_s,long double cutoff_fraction=1);

// A color-singlet vector decay (false), or its crossed fermion decay
// (true). The two fermions must both have a positive pole mass.
pair_rate inclusive_transition(const open_line&,const model&,long double s,
                               bool incoming_fermion,ew_inputs,long double alpha_s,
                               long double cutoff_fraction=1,unsigned order=96);

inline evaluated_line evaluate_open_line(const open_line& f,const model& m,long double s,ew_inputs in) {
    return evaluate_open_line(f,m,s,in,model_alpha_s(m));
}
inline evaluated_line evaluate_open_line(const open_line& f,const model& m,long double s) {
    return evaluate_open_line(f,m,s,model_ew_inputs(m));
}
inline pair_rate inclusive_pair(const open_line& f,const model& m,long double s,ew_inputs in) {
    return inclusive_pair(f,m,s,in,model_alpha_s(m));
}
inline pair_rate inclusive_pair(const open_line& f,const model& m,long double s) {
    return inclusive_pair(f,m,s,model_ew_inputs(m));
}
inline pair_rate inclusive_transition(const open_line& f,const model& m,long double s,bool incoming,ew_inputs in) {
    return inclusive_transition(f,m,s,incoming,in,model_alpha_s(m));
}
inline pair_rate inclusive_transition(const open_line& f,const model& m,long double s,bool incoming) {
    return inclusive_transition(f,m,s,incoming,model_ew_inputs(m));
}
} // namespace hepcat::sm_loop
