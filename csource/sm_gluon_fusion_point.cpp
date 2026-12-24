#include "sm_gluon_fusion_point.hpp"
#include "sm_tensor_event.hpp"
#include <algorithm>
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
    return sum/divisor;
}

namespace {
R threshold_for(const std::string& key,const ew_inputs& in) {
    auto mass=[&](char c){return c=='Z'?in.mz:c=='h'?in.mh:0.L;};
    if (key.front()=='G')
        return key[1]=='W'?in.mw:std::max(mass(key[1]),mass(key[3]));
    return key=="W+W-"?2*in.mw:mass(key[0])+mass(key[1]);
}
void check_point(R threshold,R energy,R z) {
    if (!(energy>threshold && std::isfinite(energy) && std::abs(z)<1))
        throw std::invalid_argument("Expected an open two-body point");
}
}

struct gluon_fusion_kernel::state {
    const model& sm;
    ew_inputs in;
    R alpha;
    std::array<std::string,4> axes;
    R threshold;
    unsigned divisor;
    std::map<std::string,moment_detail::prepared_tensor> projections;
    state(const model& sm,const std::string& key,const ew_inputs& in,R alpha)
        :sm(sm),in(in),alpha(alpha),axes(fusion_axes(key)),threshold(threshold_for(key,in)),
         // The single incident adjoint cancels the color trace in scattering.
         divisor(key.front()=='G'?2*axes[1].size():32) {
        for (char a:axes[0]) for (char b:axes[1]) for (char c:axes[2]) for (char d:axes[3]) {
            const std::string spin{a,b,c,d};
            projections.try_emplace(spin,sew_gluon_fusion(sm,key,spin).amplitude);
        }
    }
};
gluon_fusion_kernel::gluon_fusion_kernel(const model& sm,const std::string& key,
                                         const ew_inputs& in,R alpha)
    :p(std::make_shared<state>(sm,key,in,alpha)) {}

fusion_point gluon_fusion_kernel::evaluate(R energy,R z) const {
    check_point(p->threshold,energy,z);
    fusion_point pt{p->axes,{},p->divisor};
    moment_detail::tensor_event event(p->sm,p->in,energy*energy,z,p->alpha);
    for (const auto& [spin,formula]:p->projections) {
        const auto t=event.evaluate_laurent(formula);
        if (!(std::isfinite(std::abs(t.finite)) &&
              std::abs(t.uv)+std::abs(t.ir)+std::abs(t.ir2)<=1e-10L*(1+std::abs(t.finite))))
            throw std::domain_error("Nonfinite result or uncancelled pole in induced gluon fusion");
        pt.linear.emplace(spin,t.finite);
    }
    return pt;
}

fusion_point evaluate_gluon_fusion(const model& sm,const std::string& key,
                                   R energy,R z,const ew_inputs& in,R alpha) {
    // Reject an invalid key or closed channel before symbolic preparation.
    (void)fusion_axes(key);
    check_point(threshold_for(key,in),energy,z);
    return gluon_fusion_kernel(sm,key,in,alpha).evaluate(energy,z);
}
} // namespace hepcat::sm_loop
