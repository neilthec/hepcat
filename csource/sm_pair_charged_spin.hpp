#pragma once
#include "sm_pair_charged_transfer.hpp"

namespace hepcat::sm_loop::pair_detail::charged {
inline const model_particle& neutrino(const model& sm,const std::string& name) {
    const auto& field=sm.particle(name);
    if (name!=field.name || field.spin2!=1 || field.mass=="0" || field.color!=1)
        throw std::invalid_argument("Expected a charged lepton");
    const model_particle* partner=nullptr;
    for (const auto& n:sm.particles())
        if (n.spin2==1 && n.mass=="0" && n.color==1 && pair_detail::has_exchange_pairing(sm,n,field)) {
            if (partner) throw std::invalid_argument("Ambiguous lepton current");
            partner=&n;
        }
    if (!partner) throw std::invalid_argument("No neutral partner found");
    return *partner;
}

// The incident doublet may be fully massive. Keep E+|p| explicit
// on both lines, including very small physical masses.
inline spin prepare(const two_mass_parameters<S>& k,S z,S m1,S n,S m2,std::array<int,4> h,S n1=0) {
    using std::sqrt;
    spin state(k,z,h);
    const S r=state.root;
    const S c=sqrt((1+z)/2),d=sqrt((1-z)/2);
    const S ki=n1==0?(k.s-m1*m1)/(2*r):
        sqrt((k.s-(n1+m1)*(n1+m1))*(k.s-(n1-m1)*(n1-m1)))/(2*r);
    const S E=(k.s+n*n-m2*m2)/(2*r);
    const S kf=n==0?E:sqrt((k.s-(n+m2)*(n+m2))*(k.s-(n-m2)*(n-m2)))/(2*r);
    const S plus=n1==0?2*ki:(k.s+n1*n1-m1*m1)/(2*r)+ki;
    state.p={plus,0,0,n1*n1/plus};
    const S x=2*kf*c*d;
    state.Q={E+kf*z,x,x,E-kf*z};
    state.P=state.Q-state.L;
    using pair=std::array<S,2>;
    auto anti=[](int spin,S m,S t){return spin>0?pair{t,-m/t}:pair{m/t,-t};};
    auto fermion=[](int spin,S m,S t){return spin>0?pair{m/t,t}:pair{t,m/t};};
    const S anti_scale=n1==0?sqrt(r):sqrt((k.s-n1*n1+m1*m1)/(2*r)+ki);
    state.initial={m1,anti(h[1],m1,anti_scale),fermion(h[0],n1,sqrt(plus)),
                   h[1]>0?pair{1,0}:pair{0,1},h[0]>0?pair{1,0}:pair{0,1}};
    state.final={m2,fermion(h[2],n,sqrt(E+kf)),
                 anti(h[3],m2,n==0?sqrt(r):sqrt((k.s-n*n+m2*m2)/(2*r)+kf)),
                 h[2]>0?pair{c,d}:pair{-d,c},h[3]>0?pair{c,d}:pair{-d,c}};
    state.ki=ki;
    state.kf=kf;
    return state;
}
} // namespace hepcat::sm_loop::pair_detail::charged
