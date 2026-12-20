#pragma once
#include "sm_pair_photon.hpp"
#include <functional>

namespace hepcat::sm_loop {

// Neutral exchange, distinct charged fermion lines. The initial leptons
// are massless. This is the MS-bar hard coefficient, before beam PDFs.
struct charged_pair_options {
    long double factorization_scale=0;  // GeV, zero selects sqrt(s)
    unsigned order=32;
    // Optional replacement for the real interference only, e.g. SPINAS.
    // Return the spin-averaged 2 Re(I*F) in pair_photon_evaluator variables.
    std::function<long double(long double,long double,long double,long double)> interference;
    massive_current_options current;
};
struct charged_pair_rate {
    long double born, inclusive; // GeV^-2
    integrated_photon virt,real; // real includes the beam counterterm
    integrated_photon initial,final,interference,counterterm;
    long double final_remainder,interference_remainder; // full-range subtraction
    long double born_error; // absolute difference of the two Born integrations
};
charged_pair_rate integrate_charged_pair(const massive_pair_formula&,const model&,
                                        long double s,ew_inputs,charged_pair_options={});

// Independent Born and virtual angular integration for the charged beam.
// Each coefficient includes the incident average and two-body phase space.
namespace pair_detail {
void charged_virtual(charged_pair_rate&,const massive_pair_formula&,const model&,
                     long double s,ew_inputs,const charged_pair_options&);
}
} // namespace hepcat::sm_loop
