#pragma once
#include "sm_ww_neutral.hpp"
#include "sm_ww_current_kernel.hpp"
#include "sm_pair_weak_vertex_kernel.hpp"
#include "sm_pair_boson_vertex_kernel.hpp"

namespace hepcat::sm_loop::ww_detail {

template<class V> struct neutral_shifts {
    V de,ds,dW,aa_h,az_h,zz,hh,left,right,mass;
};
neutral_shifts<photon_detail::scalar> neutral_variations(Algebra&,const model&,
                                                       const std::string&,photon_detail::scalar);

template<class T> struct neutral_paths {
    std::vector<pair_detail::vertex_path<T>> fermion;
    std::vector<pair_detail::boson_path<T>> boson;
    template<class Get>
    neutral_paths(const model& sm,const std::string& beam,Algebra& a,Get get)
        :fermion(pair_detail::vertex_paths<T>(sm,beam,beam,a,get,pair_detail::vertex_scope::incoming_electroweak)),
         boson(pair_detail::boson_paths<T>(sm,beam,beam,a,get,pair_detail::vertex_scope::incoming_electroweak)) {}
};

// Contract the on-shell W pair first. Its vector product obeys K.J=0
// identically. Both chiralities see the same source up to adjugation.
// The scalar source replaces a fermion spectator -y times its scalar
// spinor product by the positive hWW coupling times X.Y.
template<class T,class V,class Integral,class Local>
void neutral_sew(ww_neutral_terms<V>& o,const input<T>& d,const point<T>& v,T z,ww_spins h,
                 const neutral_paths<T>& paths,const neutral_shifts<V>& r,
                 T norm,Integral& integral,Local local) {
    const T s=v.s,ph=d.e/s,weak=d.gz/(s-d.mz*d.mz);
    const T scalar=d.hww*v.dot(v.X,v.Y)/(s-d.mh*d.mh);
    two_mass_parameters<T> params{};
    params.s=s; params.beam_mass=d.mass; params.m=d.mw;
    const pair_detail::virtual_spin<T> spin(params,z,{h[0],h[1],1,-1});
    o.bosonic=v.dress(d,r.de,r.ds,r.dW,r.aa_h,r.az_h,r.zz,r.hh,true);
    o.external=((r.left+r.right)/2+r.mass/d.mass)*v.higgs;
    for (int i:{0,1}) {
        const auto weight=d.charge*ph+(i?d.right:d.left)*weak;
        o.external=o.external+(i?r.right:r.left)*weight*spin.initial.sandwich(i,i,v.J.at(i));
    }
    for (const auto& p:paths.fermion) {
        typename pair_detail::vertex_path<T>::center c{};
        for (int i:{0,1}) {
            const auto e=i?p.photon.r:p.photon.l,g=i?p.z.r:p.z.l,y=i?p.yukawa.r:p.yukawa.l;
            c.vector[i]=c.raw[i]=(e*ph+g*weak)*v.J.at(i);
            c.scalar[i]=c.raw_scalar[i]=y*scalar;
        }
        const T m=p.external*p.external,b=p.boson2,u=p.mass*p.mass;
        auto& group=b==0?o.photon:o.fermion;
        auto contraction=[&](bool dual) {
            V value{};
            const T angular=p.sew(spin,c,dual,[&](unsigned mask,int i,int j,T weight) {
                if (weight==0) return;
                const auto moment=mask==3?integral({},{b},i,j):
                    mask?integral({m},{b,u},i,j):integral({m,s,m},{b,u,u},i,j);
                value=value+(norm*weight)*moment;
            });
            return std::pair{value,angular};
        };
        const auto [value,angular]=contraction(false);
        // On the massless link only the angular continuation distinguishes
        // the two projections. Evaluate that triangle once.
        group.projected=group.projected+(b==0?value:contraction(true).first);
        group.full=group.full+value+local(norm*angular);
    }
    for (const auto& p:paths.boson) {
        const auto source=(p.photon*ph+p.z*weak)*v.J;
        const T angular=p.sew(spin,{source,source,-p.higgs*scalar},
            [&](bool dual,unsigned mask,int i,int j,T weight) {
                auto& value=dual?o.boson.projected:o.boson.full;
                const auto moment=p.integral(s,mask,[&](std::vector<T> inv,std::vector<T> mass) {
                    return integral(inv,mass,i,j);
                });
                value=value+(norm*weight)*moment;
            });
        o.boson.full=o.boson.full+local(norm*angular);
    }
    o.loop=o.fermion.full+o.boson.full+o.photon.full+o.bosonic+o.external;
}
} // namespace hepcat::sm_loop::ww_detail
