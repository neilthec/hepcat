#pragma once
#include "amp_expression.hpp"
#include "sm_ew.hpp"

#include <complex>
#include <string>

namespace hepcat::sm_loop {

// Coefficients relative to the external electric coupling e Q_f. The
// two W pieces have the photon on the charged partner or on the vector.
// The gluon term is the QCD contribution to the electromagnetic moment.
struct static_moment_formula {
    std::string field,partner;
    amp_expression photon,gluon,z,h,w_fermion,w_vector,total;
    // Real on-shell charge shift (the tree coefficient is one).
    amp_expression charge_vertex,charge_counterterm,charge_loop;
};
struct static_moment_result {
    std::complex<long double> photon,gluon,z,h,w_fermion,w_vector,total;
    std::complex<long double> charge_vertex,charge_counterterm,charge_loop;
};

// LoopStatic[i,j,s,a,b] is the integral from 0 to 1 of
// t^i (1-t)^j / [(1-t)a + t b - t(1-t)s - i0]. All masses are squared.
std::complex<long double> static_moment_integral(unsigned i,unsigned j,
                                                long double s,long double a,long double b);

static_moment_formula sew_static_moment(const model&,const std::string& field);
static_moment_result evaluate_static_moment(const static_moment_formula&,const model&,
                                            ew_inputs,long double alpha_s);
static_moment_result evaluate_static_moment(const static_moment_formula&,const model&);

} // namespace hepcat::sm_loop
