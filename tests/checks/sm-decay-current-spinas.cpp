// Compile against the generated SPINAS client. Check the complete
// parent spin density, including phases, and an explicit virtual-only call.
#include "charged.hpp"
#include <algorithm>
#include <iomanip>
#include <iostream>

namespace {
using namespace charged_project;
real worst=0;
unsigned count=0;

void check(complex x,complex y,const std::string& what,real scale=1) {
    const auto err=std::abs(x-y)/std::max({scale,std::abs(x),std::abs(y)});
    if (!(err<4.e-12L)) {
        std::cerr<<what<<"   "<<x<<" vs "<<y<<"    "<<err<<'\n';
        throw std::runtime_error("Inconsistent SPINAS decay");
    }
    worst=std::max(worst,err);
    ++count;
}

void rotations() {
    for (const auto z:{-1.L,-.27L,0.L,.6L,1.L}) for (auto phi:{0.L,.7L,2.2L}) {
        const direction n(z,phi);
        for (int s:{0,1,2}) for (int a=-s;a<=s;a+=2) for (int b=-s;b<=s;b+=2) {
            complex v{};
            for (int h=-s;h<=s;h+=2) v+=std::conj(n.rotate(s,h,a))*n.rotate(s,h,b);
            check(v,a==b?1:0,"Unitary spin rotation");
            check(direction(1).rotate(s,a,b),a==b?1:0,"Polar axis");
        }
    }
    for (const auto bad:{-1.1L,1.1L}) {
        try { (void)direction(bad); } catch(const std::invalid_argument&) { continue; }
        throw std::runtime_error("Invalid direction accepted");
    }
}

void verify(const hepcat::model& sm) {
    unsigned families=0,rows=0;
    for (const auto& [p,a,b]:decay_current_channels(sm)) {
        ++families;
        const decay d(sm,p,a,b);
        const auto& x=d.reduced();
        const auto s=d.twice_spin();
        const auto scale=std::sqrt(x.born);
        const std::string process=p+" -> "+a+" "+b;
        if (!(scale>0)) throw std::runtime_error("Missing nonzero tree "+process);
        for (const auto& r:x.helicities) {
            ++rows;
            for (const auto z:{1.L,-.27L,.6L,-1.L}) {
                const direction n(z,.37L);
                real B=0;
                complex P{},V{},Q{},G{};
                for (int h=-s;h<=s;h+=2) {
                    const auto v=d.amp(h,r.first,r.second,n);
                    const auto bstar=std::conj(v.ew.tree);
                    B+=std::norm(bstar);
                    P+=bstar*v.ew.ir; V+=bstar*v.ew.finite;
                    Q+=bstar*v.qcd.ir; G+=bstar*v.qcd.finite;
                    check(v.ew.uv,{},process+" UV",scale);
                    check(v.qcd.uv,{},process+" QCD UV",scale);
                    if (z==1 && h==r.first-r.second) {
                        check(v.ew.tree,r.ew.tree,process+" Born",scale);
                        check(v.ew.finite,r.ew.finite,process+" EW",scale);
                        check(v.qcd.finite,r.qcd.finite,process+" QCD",scale);
                    }
                }
                const auto t=std::conj(r.ew.tree);
                check(B,std::norm(t),process+" Born sum",x.born);
                check(P,t*r.ew.ir,process+" IR sum",x.born);
                check(V,t*r.ew.finite,process+" EW sum",x.born);
                check(Q,t*r.qcd.ir,process+" QCD IR sum",x.born);
                check(G,t*r.qcd.finite,process+" QCD sum",x.born);
            }
        }
    }
    if (families!=28 || rows!=104) throw std::runtime_error("Incomplete decay set");
    const auto f=sew_decay_current(sm,"h","e","E");
    const auto in=model_ew_inputs(sm);
    const auto all=evaluate_massive_current(f.ew,sm,in);
    massive_current_options o;
    o.virtual_only=true;
    const auto v=evaluate_massive_current(f.ew,sm,in,o);
    if (!(all.inclusive_width>0 && all.born_width>0 && v.born_width==0 &&
          v.inclusive_width==0 && v.real.finite==0))
        throw std::runtime_error("Wrong integration mode");
    check(v.finite,all.finite,"Virtual result changed with radiation switch",all.born);
    check(v.single_pole,all.single_pole,"Pole changed with radiation switch",all.born);
    std::cout<<families<<" charged families, "<<rows<<" spin pairs, "<<count
             <<" coefficient checks, maximum scaled difference "<<worst<<'\n';
}
}
int main(int argc,char** argv) try {
    if (argc!=2) throw std::invalid_argument("Supply the model directory");
    const hepcat::model sm(argv[1],1,"SM",4);
    std::cout<<std::setprecision(12);
    rotations();
    verify(sm);
} catch (const std::exception& e) {std::cerr<<e.what()<<'\n';return 1;}
