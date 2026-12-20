#pragma once
#include "sm_massive_photon.hpp"

namespace hepcat::sm_loop {

// field=f and partner=g label particles along a charged fermion line.
// incoming_fermion selects g -> f W gamma instead of W -> f gbar gamma.
// The tree couplings and the signs of both charges come from model 1.
struct charged_photon_formula {
    std::string field,partner,boson;
    bool incoming_fermion;
    amp_expression square;
    amp_expression first_charge,second_charge,primary_coupling,axial_coupling;
    amp_expression born;
    // Integrate as for a neutral pair, with x_max=1-(m+n)^2/P^2
    // for parent mass P and outgoing masses m,n.
    massive_radiation real;
};

charged_photon_formula sew_charged_photon(const model&,const std::string& field,
                                           const std::string& partner,const std::string& boson,
                                           bool incoming_fermion);
// All outgoing, x=2(p_f,k), y=2(p_gbar,k). In a fermion decay y is
// negative and -x-y=2(p_W,k) is positive. The photon is k.
long double radiative_square(const charged_photon_formula&,const model&,ew_inputs,
                             long double x,long double y);

// Charged particles must have positive masses. The neutral daughter
// may be massless. Raw terms include couplings, spin and color, in
// the units of 2 Re(B*V) before the two-body phase space.
integrated_photon integrate_photon(const charged_photon_formula&,const model&,ew_inputs,
                                   long double cutoff_fraction=1);
} // namespace hepcat::sm_loop
