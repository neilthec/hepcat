#pragma once
#include "sm_symbolic_inputs.hpp"
#include <algorithm>
#include <stdexcept>

namespace hepcat::sm_loop::gluon_detail {
inline void require(bool ok,const char* reason) {
    if (!ok) throw std::invalid_argument(reason);
}

// Verify both cubic spinor seeds and the common coupling, independently
// of flavors selected as active in a particular massless calculation.
inline Id strong_coupling(const model& sm,Algebra& a) {
    const symbolic::inputs in(sm,a);
    const auto& particles=sm.particles();
    const auto octet=[](const model_particle& p) {
        return p.spin2==2 && p.mass=="0" && p.color==8;
    };
    require(std::count_if(particles.begin(),particles.end(),octet)==1,
            "Expected one massless octet species");
    const auto& adj=*std::find_if(particles.begin(),particles.end(),octet);
    const auto& src=sm.algebra();
    Id g=a.integer(0);
    for (const auto& p:sm.particles()) if (p.spin2==1 && p.color==3) {
        for (const auto& h:{adj.name,adj.antiname}) {
            const auto [l,r]=in.coupling(p,p,h);
            require(l==r && l!=a.integer(0) && (g==a.integer(0) || g==l),"Expected a common vector coupling");
            g=l;
        }
    }
    require(g!=a.integer(0),"Missing fundamental fermion coupling");
    const auto root=a.call("Power",{a.integer(2),a.exact(mpq_class(1,2))});
    for (bool angle:{true,false}) {
        const std::string h=angle?adj.antiname:adj.name, other=angle?adj.name:adj.antiname;
        auto spin=[&](int i){
            return a.call("Spinor",{a.atom("\"Helicity\""),a.atom(angle?"\"Angle\"":"\"Square\""),
                                     a.integer(i)});
        };
        auto bracket=[&](int i,int j){return a.call("SpinorChain",{spin(i),spin(j)});};
        const Id cubic=a.mul({a.pow(bracket(1,2),3),a.pow(a.mul({bracket(2,3),bracket(3,1)}),-1)});
        unsigned found=0;
        for (const auto& v:sm.vertices()) if (v.legs==std::vector<std::string>{h,h,other}) {
            require(!v.pending_constructive_derivation && a.parse(src.format(v.expression))==cubic &&
                    a.parse(src.format(v.factor))==a.mul({root,g}),"Unsupported gluon spinor seed");
            ++found;
        }
        require(found==1,"Missing or ambiguous gluon spinor seed");
    }
    return g;
}

} // namespace hepcat::sm_loop::gluon_detail
