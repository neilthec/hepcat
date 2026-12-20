#pragma once
#include "sm_four_fermion.hpp"
#include "sm_massive_current.hpp"

namespace hepcat::sm_loop {

// Massless incident lepton pair and a distinct, massive charged pair
// with neutral tree exchange. Coefficients follow fermion flow, with
// the upper (incident) chirality followed by lower incoming and outgoing.
struct pair_cycle {
    std::string first,second,partner;
    bool crossed;
    struct weight {
        int beam,in,out;
        amp_expression factor;
    };
    std::vector<weight> weights;
};
struct massive_pair_formula {
    std::string beam,field;
    std::array<neutral_formula,2> incident;
    std::array<massive_current_formula,2> final;
    std::vector<pair_cycle> cycles;
    std::vector<std::string> light;
};
massive_pair_formula sew_massive_pair(const model&,const std::string& beam,
                                      const std::string& field);

// Exact fixed-helicity projections in the scattering plane, before
// evaluating any integral or choosing numerical input parameters.
struct massive_pair_expression {
    amp_expression tree,vertices,exchange,boxes,loop;
};
massive_pair_expression massive_pair_helicity(const massive_pair_formula&,const model&,
                                              std::array<int,4>);

struct massive_pair_result {
    struct end {
        ct_value coefficient,vertices,exchange,boxes;
        std::complex<long double> pole2;
        long double born,double_pole,single_pole,finite;
    };
    // Incident fermion, incident antifermion, outgoing fermion,
    // outgoing antifermion. Twice the physical helicities.
    end helicity(std::array<int,4>) const;
    std::array<end,8> channels;
    long double born,double_pole,single_pole,finite; // no incident average
};
massive_pair_result evaluate_massive_pair(const massive_pair_formula&,const model&,
                                           long double s,long double cosine,ew_inputs,
                                           massive_current_options={});

// Neutral beams only. The Born and virtual terms include the velocity
// in the massive two-body phase space. No photon energy or angular cuts.
four_fermion_rate integrate_massive_pair(const massive_pair_formula&,const model&,
                                         long double s,ew_inputs,unsigned order=32,
                                         massive_current_options={});
// Average over beam directions, or retain the polar cosine and
// azimuth (radians) relative to the photon and final fermion plane.
// Here x=2 p_f.k and y=2 p_antifermion.k exclude the mass squares.
long double massive_pair_radiation(const massive_pair_formula&,const model&,
                                   long double s,ew_inputs,long double x,long double y,
                                   long double beam_cosine,long double beam_phi);
long double massive_pair_radiation(const massive_pair_formula&,const model&,
                                   long double s,ew_inputs,long double s13,long double s23);
} // namespace hepcat::sm_loop
