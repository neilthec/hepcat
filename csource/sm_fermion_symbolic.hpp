#pragma once

#include "amp_expression.hpp"
#include "sm_fermion_loop.hpp"

namespace hepcat::sm_loop {

// Scalar coefficients of the unlike and like two-component ends. The
// momentum invariant s and the dimension D remain independent symbols.
// Counterterms are the additive mass and full chiral field variations.
struct fermion_pencil {
    amp_expression left, right, scalar;
    amp_expression mass_ct, left_ct, right_ct;
};

// Build the expressions solely from the model and open species. No mass,
// coupling, integration scale or phase-space point is supplied here.
fermion_pencil sew_fermion(const model&, const std::string& field,
                           fermion_sector = fermion_sector::full);

// A separate evaluation step. Use the same model scope as at construction.
// The argument s is irrelevant for the already on-shell counterterms.
ew_term evaluate_fermion(const amp_expression&, const model&, long double s,
                         ew_inputs, long double alpha_s);
inline ew_term evaluate_fermion(const amp_expression& f,const model& m,long double s,ew_inputs in) {
    return evaluate_fermion(f,m,s,in,model_alpha_s(m));
}
inline ew_term evaluate_fermion(const amp_expression& f,const model& m,long double s) {
    return evaluate_fermion(f,m,s,model_ew_inputs(m));
}

} // namespace hepcat::sm_loop
