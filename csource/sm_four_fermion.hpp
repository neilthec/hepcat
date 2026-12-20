#pragma once

#include "sm_neutral_exchange.hpp"
#include <array>

namespace hepcat::sm_loop {

// Massless external fermions. p,P enter the two lines, q,Q leave.
// s=(p-q)^2 and t=(p-Q)^2 are signed, including after crossing.
// Coefficients multiply the two open spinor currents. The first
// line is leptonic. Order LL, LR, RL, RR, then exchanged LR, RL.
struct four_fermion_end {
    amp_expression spinor,tree,vertices,exchange,boxes;
    amp_expression photon_double,photon_single,photon_finite;
    amp_expression tree_amplitude() const;
    amp_expression loop_amplitude() const;
};
struct four_fermion_formula {
    std::string first,second,first_out,second_out;
    std::vector<std::string> light;
    std::array<four_fermion_end,6> channels;
    unsigned cycles;
    bool crossed_charged;
};
four_fermion_formula sew_four_fermion(const model&,const std::string& first,
                                      const std::string& second);

// Annihilation f + anti-q -> Q + anti-g. Supply {f,q,Q,g}, e.g.
// {"ne","e","u","d"} for the two unlike charged currents.
four_fermion_formula sew_four_fermion(const model&,const std::array<std::string,4>& fields);

struct four_fermion_result {
    struct end {
        ct_value coefficient; // includes all terms except the double pole
        std::complex<long double> pole2;
        ct_value vertices,exchange,boxes;
        long double born,double_pole,single_pole,finite;
    };
    // Twice each physical helicity, with the incident particles first.
    end helicity(std::array<int,4> h,bool scattering=false) const;
    std::array<end,6> channels;
    long double born,double_pole,single_pole,finite; // spin sum, before averaging
};
four_fermion_result evaluate_four_fermion(const four_fermion_formula&,const model&,
                                          long double s,long double t,ew_inputs);

// Total annihilation with neutral incident particles, distinct flavor,
// and no charged exchange. Full angular and photon phase space. Natural
// units, with one incident helicity per neutrino. Electroweak only.
struct four_fermion_radiation {
    amp_expression born,double_pole,single_pole,finite;
};
struct four_fermion_rate {
    long double born,born_error; // exact integral and angular quadrature difference
    integrated_photon virt,real;
    long double inclusive;
};
four_fermion_radiation sew_final_photon(const four_fermion_formula&,const model&);
four_fermion_rate integrate_four_fermion(const four_fermion_formula&,const model&,
                                        long double s,ew_inputs,unsigned order=32);
} // namespace hepcat::sm_loop
