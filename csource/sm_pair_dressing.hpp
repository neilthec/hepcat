#pragma once
#include "sm_pair_closed.hpp"
#include "sm_pair_virtual_spin.hpp"

namespace hepcat::sm_loop::pair_detail {
// After the two end variations the internal field factors cancel the
// field subtraction on the sewn product. The remaining inputs are bare
// two-point projections and real on-shell parameter shifts. Here de, ds,
// dc and dv are relative changes and dz is the change in MZ squared.
template<class C,class X>
closed_pair_factors<C> dress(X s,X z,X h,X tanw,C de,C ds,C dc,C dv,C dz,
                             C aa,C az,C zz,C parallel,C higgs_difference) {
    return {2*de-aa/s,
            -az/s-2*tanw*ds,
            2*(de-ds-dc)-(zz-dz)/(s-z),
            parallel/z-2*dv,
            -higgs_difference/(s-h)-2*dv};
}

template<class C,class X>
closed_pair_factors<C> project(const closed_pair_factors<C>& c,const X& p) {
    return {p.photon*c.photon,p.mixing*c.mixing,p.weak*c.weak,
            p.first[4]*c.longitudinal,p.first[3]*c.higgs};
}

// At a same-chirality end the two external half residues add to
// one full residue. With a scalar interaction the two halves differ.
// Hold spinors and on-shell kinematics fixed during the variation.
template<class C> struct end_shift { C left,right,mass; };

template<class T,class C>
C external_ends(const virtual_spin<T>& spin,end_shift<C> initial,end_shift<C> final) {
    const auto& k=spin.k;
    using mat=dyad<T>;
    const mat unit{1,0,0,1};
    const auto& x=spin.initial;
    const auto& y=spin.final;
    const auto g=k.beam_charge*k.final_charge/k.s;
    C result{};
    for (int i:{0,1}) for (int j:{0,1}) {
        const auto a=i?k.beam_right:k.beam_left;
        const auto b=j?k.final_right:k.final_left;
        const auto u=trace<T>([&](mat p,mat q){
            return x.sandwich(i,i,p.at(i))*y.sandwich(j,j,q.at(j));
        });
        const auto time=spin.spacelike_pair?
            x.sandwich(i,i,spin.L.at(i))*y.sandwich(j,j,spin.L.at(j))/k.s:
            x.sandwich(i,i,unit)*y.sandwich(j,j,unit);
        const auto current=(u-time)*(g+a*b/(k.s-k.mz2))-time*a*b/k.mz2;
        result=result+current*((i?initial.right:initial.left)+(j?final.right:final.left));
    }
    // A neutral lepton has no scalar end and no relative mass shift.
    if (k.beam_mass==0 || k.m==0) return result;
    const auto scalar=-k.beam_yukawa*k.final_yukawa*x.scalar(false)*y.scalar(false)/(k.s-k.mh2);
    return result+scalar*((initial.left+initial.right+final.left+final.right)/2+
                          initial.mass/k.beam_mass+final.mass/k.m);
}
} // namespace hepcat::sm_loop::pair_detail
