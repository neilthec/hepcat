#pragma once
#include "sm_static_spinas.hpp"

namespace hepcat::sm_loop {

// Color current at k^2=0 for a perturbative massive quark. Coefficients
// multiply g_s T^a. The magnetic coefficient has a genuine single IR pole.
// At this order the charge and residue shifts leave the magnetic term alone.
struct static_gluon_formula {
    std::string field,partner;
    amp_expression photon,z,h,w,abelian,adjoint,total;
    amp_expression vertex_ew,vertex_qcd,shift_ew,shift_qcd,charge_loop;
};
struct static_gluon_result {
    ew_term photon,z,h,w,abelian,adjoint,total;
    ew_term vertex_ew,vertex_qcd,shift_ew,shift_qcd,charge_loop;
};

static_gluon_formula sew_static_gluon(const model&,const std::string& field);
static_gluon_result evaluate_static_gluon(const static_gluon_formula&,const model&,
                                         ew_inputs,long double alpha_s);
static_gluon_result evaluate_static_gluon(const static_gluon_formula&,const model&);

// These symbolic currents include ColorGenerator[2,1,3]. Incoming column,
// outgoing row and transverse color dyad share the static photon conventions.
static_current static_gluon_spinors(const model&,const static_gluon_formula&);
void write_static_gluon_spinas(const model&,const std::filesystem::path&);
} // namespace hepcat::sm_loop
