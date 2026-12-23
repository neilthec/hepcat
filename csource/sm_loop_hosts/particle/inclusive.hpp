#pragma once
#include "sm_decay_current.hpp"
#include "sm_yukawa.hpp"
#include <cmath>
#include <stdexcept>

namespace hepcat::sm_loop {
// The virtual interference comes from the SPINAS decay project. Add
// integrated radiation in the same mass and spin convention. The return
// value still needs the distinguishable two-body phase-space factor.
inline long double inclusive_decay_weight(const model& sm,const decay_current_formula& f,
                                           const decay_current_result& v,long double mass,
                                           long double m1,long double m2,
                                           const running_yukawas* y=nullptr) {
    if (y && !(f.parent=="h" && f.qcd && f.qcd->scalar && f.ew.field==f.ew.partner))
        throw std::invalid_argument("Running Yukawa decay requires a scalar and a quark pair");
    const auto ew=model_ew_inputs(sm);
    const auto x=evaluate_massive_current(f.ew,sm,ew);
    if (!(std::abs(v.ew_pole+x.real.single_pole)+std::abs(x.double_pole)<1.e-9L*v.born))
        throw std::runtime_error("Uncancelled photon pole in decay");
    auto total=v.born+v.ew_finite+x.real.finite;
    const auto phase=std::sqrt((1-std::pow((m1+m2)/mass,2))*
                               (1-std::pow((m1-m2)/mass,2)))/
                     (16*std::acos(-1.L)*mass);
    if (!(std::abs(total*phase-x.inclusive_width)<1.e-9L*phase*v.born))
        throw std::runtime_error("EW width normalization failed");
    if (f.qcd) {
        // The common Born term enters once. Use the real remainder
        // with exactly the spin average of the exported virtual result.
        const auto m=f.ew.boson=="Z"?ew.mz:f.ew.boson=="h"?ew.mh:ew.mw;
        const auto q=f.ew.field==f.ew.partner?inclusive_pair(*f.qcd,sm,m*m,ew):
                                               inclusive_transition(*f.qcd,sm,m*m,f.crossed,ew);
        const auto line=evaluate_open_line(*f.qcd,sm,m*m,ew);
        const auto norm=2*v.born*line.loop_factor;
        const auto correction=v.qcd_finite+norm*(q.soft_finite+q.real_remainder);
        if (!(std::abs((v.born+correction)*phase-q.width)<1.e-8L*phase*v.born))
            throw std::runtime_error("QCD width normalization failed");
        if (y) {
            // Every QCD amplitude for the decay (including real emission)
            // has exactly one scalar end. Interfere the shifted virtual
            // once, then add the independently finite EW contribution.
            const auto& a=y->quarks.at(f.ew.field);
            total=a.ratio*a.ratio*(v.born+correction+2*a.delta*v.born)
                +v.ew_finite+x.real.finite;
        } else total+=correction;
    }
    return total;
}
} // namespace hepcat::sm_loop
