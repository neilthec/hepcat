#pragma once

#include "sm_gluon_loop.hpp"
#include "sm_gluon_box.hpp"

namespace hepcat::sm_loop {

// QCD correction to a transverse, colorless spin-one current decaying
// to massless q(1)+ qbar(2)- g(3)+. Legs 4-,5+ project the parent.
// Common i, color, g_s, and the normalization of the projector stripped.
// One-loop entries are in units of alpha_s/(4 pi) in the HV scheme.
struct three_jet_formula {
    amp_expression tree, finite_open, finite_axial;
};
three_jet_formula symbolic_three_jet();

// Same primitive, evaluated at the five spinors of the decay projector.
// Supply the upper and lower masses of ONE doublet. Multiply finite_axial
// by its gL-gR. Multiply tree and finite_open by the external quark gR.
struct jet_helicity {
    std::complex<long double> tree, finite_open, finite_axial;
};
jet_helicity three_jet_amplitude(const std::array<box_spinors,5>&,
                                 long double mu,long double upper_mass,
                                 long double lower_mass,unsigned nc=3);

// The upper and lower members have opposite axial couplings.
// The masses enter the closed current only. The active flavors in
// alpha_s are massless, with heavy flavors decoupled at zero momentum.
struct jet_doublet {
    long double upper_mass, lower_mass, upper_axial;
};
struct three_jet_current {
    long double vector, axial; // (gL+gR)/2, (gL-gR)/2
    std::vector<jet_doublet> doublets;
    unsigned nf=5, nc=3;
};

// Average parent polarizations, sum final colors and helicities.
// All Laurent coefficients multiply Born times alpha_s/(2 pi).
// The axial interference is already included in finite.
struct three_jet_value {
    long double born, double_pole, single_pole, finite, axial_interference;
};
three_jet_value three_jet_decay(const three_jet_current&,long double s12,
                               long double s13,long double s23,
                               long double mu,long double alpha_s);

} // namespace hepcat::sm_loop
