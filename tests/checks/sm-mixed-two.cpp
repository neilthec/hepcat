// Check the exact reflection identities and compare with the unreduced
// scalar-moment calculation at spacelike momenta, including X=p.
#include "sm_mixed_two.hpp"
#include "sm_loop_products.hpp"
#include "validation_color.hpp"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>

namespace {
using C=std::complex<long double>;
using X=hepcat::sm_loop::loop_dyad;
using hepcat::loop_sewing::integral::momentum;

X shifted(X x,C c,const X& y) {
    for (unsigned i=0;i<4;++i) x[i]+=c*y[i];
    return x;
}
X adj(const X& x) {return {x[3],-x[1],-x[2],x[0]};}
C trace(const X& x,const X& y) {
    return x[0]*y[0]+x[1]*y[2]+x[2]*y[1]+x[3]*y[3];
}
C dot(const X& x,const X& y) {return trace(x,adj(y))/2.L;}

// Independent Feynman numerator check in four dimensions. Factor out
// the scalar and vector couplings and measure momenta in units of the
// internal mass. All three momenta at the vector vertex are incoming.
// Do not put either internal momentum on shell.
void check_reflection() {
    const X frame[]={momentum(1,0,0,0),momentum(0,1,0,0),
                     momentum(0,0,1,0),momentum(0,0,0,1)};
    const X k=momentum(1,-5,3,2);
    for (const auto& p:{momentum(6,2,2,0),momentum(2,6,-2,2)}) {
        const X r=shifted(k,-.5L,p),s=shifted(shifted({},-1,k),-.5L,p);
        const X transverse=shifted({},dot(p,frame[0]),frame[1]);
        const X t=shifted(transverse,-dot(p,frame[1]),frame[0]);
        if (dot(p,t)!=C{}) throw std::logic_error("Expected transverse test end");
        for (const auto& x:{p,t,frame[2]}) {
            // The W spin sums act on opposite ends of the scalar vertex.
            auto boson=[&](const X& a,const X& b) {
                C sum{};
                for (const auto& u:frame) {
                    const X l=shifted(u,-dot(u,a),a),v=shifted(u,-dot(u,b),b);
                    sum+=dot(u,u)*(dot(x,l)*dot(shifted(p,-1,a),v)
                                 +dot(l,v)*dot(shifted(a,-1,b),x)
                                 +dot(v,x)*dot(shifted(b,-1,p),l));
                }
                return sum;
            };
            // The two fermion momenta in charge-flow order are r and -s.
            auto left=[&](const X& a,const X& b){return trace(x,adj(a))-trace(x,adj(b));};
            auto right=[&](const X& a,const X& b){return trace(adj(x),a)-trace(adj(x),b);};
            if (left(r,s)!=right(r,s) || left(r,s)!=-left(s,r) || boson(r,s)!=-boson(s,r))
                throw std::logic_error("Mixed Feynman numerators failed reflection");
            if (x==p && (left(r,s)==C{} || boson(r,s)==C{}))
                throw std::logic_error("Vacuous longitudinal check");
        }
    }
}
} // namespace

int main(int argc,char** argv) try {
    check_reflection();
    using namespace hepcat::sm_loop;
    using hepcat::loop_sewing::integral::momentum;
    const hepcat::model sm(argc>1?argv[1]:"models",1,"SM",4);
    const boson_loops raw(sm,model_ew_inputs(sm));
    auto require=[](bool ok) {
        if (!ok) throw std::runtime_error("Mixed two-point check failed");
    };
    // Check Tr(T^a) with the independent integer color representation.
    const hepcat::validation_detail::color_basis su3;
    for (const auto& t:su3.b)
        require(t[0][0]+t[1][1]+t[2][2]==std::complex<int>{});
    unsigned count=0;
    long double worst=0;
    auto check=[&](std::string a,std::string b,bool color) {
        const auto value=sew_mixed_two(sm,a,b);
        require(value.products==(color?6u:10u));
        require(value.color_traces==(color?6u:0u));
        require(value.fermion_pairs==(color?0u:9u));
        require(value.vector_pairs==(color?0u:1u));
        for (const auto& v:{value.uv,value.finite}) {
            require(v.str()=="0" && v.latex()=="0" && v.mathematica(false)=="0");
            require(v.particle_count()==2);
        }
        for (long double E:{15.L,145.L}) {
            const auto p=momentum(0,0,0,E),q=momentum(0,0,0,-E);
            const auto x=momentum(0,1,0,0);
            for (auto sector:{ew_sector::bosons,ew_sector::fermions}) {
                if (color && sector==ew_sector::bosons) continue;
                product_options opt;
                opt.sector=sector;
                opt.order=32;
                for (const auto& u:{p,x}) {
                    const auto f=raw.proper({{a,p,u},{b,q,u}},opt);
                    for (auto z:{f.loop.uv,f.loop.finite}) {
                        worst=std::max(worst,std::abs(z));
                        require(std::abs(z)<1.e-9L);
                    }
                    ++count;
                }
            }
        }
    };
    for (std::string v:{"A.+","A.-","Z"}) {
        check(v,"h",false);
        check("h",v,false);
    }
    for (std::string v:{"A.+","A.-","Z","h"}) {
        check("G.+",v,true);
        check(v,"G.-",true);
    }
    require(sew_mixed_two(sm,"G","A").color_traces==6);
    require(sew_mixed_two(sm,"A","h").fermion_pairs==9);
    for (auto [a,b]:{std::pair{"Z","Z"},{"A","Z"},{"G","G"},{"h","h"},{"W+","h"}}) {
        bool caught=false;
        try { (void)sew_mixed_two(sm,a,b); }
        catch (const std::invalid_argument&) {caught=true;}
        require(caught);
    }
    std::cout<<"Mixed two-point spin and color identities. "<<count
             <<" direct UV and finite probes, maximum absolute residual "<<worst<<'\n';
    return 0;
} catch(const std::exception& e) {
    std::cerr<<e.what()<<'\n';
    return 1;
}
