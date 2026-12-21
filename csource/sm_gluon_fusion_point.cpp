#include "sm_gluon_fusion_point.hpp"
#include "sm_tensor_event.hpp"
#include <cmath>
#include <stdexcept>

namespace hepcat::sm_loop {
using R=long double;
using C=std::complex<R>;
C fusion_point::helicity(std::array<int,4> h) const {
    for (int j=0;j<4;++j) {
        if (axes[j]=="h"?h[j]!=0:
            (h[j]!=-2 && h[j]!=2 && !(h[j]==0 && axes[j].size()==3)))
            throw std::invalid_argument("Invalid doubled spin for gluon fusion");
    }
    C sum{};
    for (const auto& [spin,v]:linear) {
        C w=1;
        for (int j=0;j<4;++j) {
            const bool scalar=spin[j]=='h' || spin[j]=='L';
            if ((h[j]==0)!=scalar) {w=0;break;}
            if (!scalar) w*=std::sqrt(.5L)*(spin[j]=='y'?C(0,j==0 || j==3?-1:1):C(-h[j]/2,0));
        }
        sum+=w*v;
    }
    return sum;
}
R fusion_point::averaged() const {
    R sum=0;
    for (const auto& [spin,v]:linear) sum+=std::norm(v);
    return sum/32; // eight equal colors, average over 4*64 initial states
}

fusion_point evaluate_gluon_fusion(const model& sm,const std::string& key,
                                   R energy,R z,const ew_inputs& in,R alpha) {
    auto axes=fusion_axes(key);
    auto mass=[&](char c){return c=='Z'?in.mz:c=='h'?in.mh:0.L;};
    const R threshold=key=="W+W-"?2*in.mw:mass(key[0])+mass(key[1]);
    if (!(energy>threshold && std::isfinite(energy) && std::abs(z)<1))
        throw std::invalid_argument("Expected an open two-body point");
    fusion_point pt{axes,{}};
    moment_detail::tensor_event event(sm,in,energy*energy,z,alpha);
    for (char a:axes[0]) for (char b:axes[1]) for (char c:axes[2]) for (char d:axes[3]) {
        const std::string spin{a,b,c,d};
        const auto f=sew_gluon_fusion(sm,key,spin);
        const auto t=event.evaluate(f.amplitude);
        if (std::abs(t.uv)+std::abs(t.ir)>1e-10L*(1+std::abs(t.finite)))
            throw std::domain_error("Uncancelled pole in induced gluon fusion");
        pt.linear.emplace(spin,t.finite);
    }
    return pt;
}
} // namespace hepcat::sm_loop
