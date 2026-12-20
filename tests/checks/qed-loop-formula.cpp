// Build the exact moments without selecting a spin state or phase-space point.
// The separate numerical contraction starts with the external states instead.
#include "qed_loop_formula.hpp"
#include <cmath>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>
using namespace hepcat::qed_loop;
using process=std::vector<external>;
const value I{0,1};
real worst=0;
void compare(value a,value b) {
    const auto err=std::abs(a-b)/std::max(real(1.e-8L),std::abs(b));
    if(!(err<2.e-9L)) {
        std::cerr<<"Symbolic "<<a<<" direct "<<b<<" error "<<err<<"\n";
        throw std::runtime_error("Inconsistent loop moments");
    }
    worst=std::max(worst,err);
}

int main(int argc,char** argv) try {
    const auto path=argc>1?argv[1]:"models";
    hepcat::model v(path,3,"QED",3),t(path,4,"QED",4);
    const one_loop engine(v,t,{1,.6L,.5L,8,3});
    const auto e=leg::electron,E=leg::positron,A=leg::photon;
    const auto in=electron_state({1.25L,0,0,-.75L},1,0);
    const auto out=electron_state({1.25L,0,0,.75L},1,0,true);
    auto test=[&](const process& p,bool print=false) {
        std::vector<leg> names;
        for(const auto& x:p) names.push_back(x.type);
        loop_formula f(names);
        const auto reference=engine.prepare(p), result=f.prepare(engine,p);
        if(reference.cycles()!=f.cycles() || f.cycles()!=result.cycles())
            throw std::runtime_error("Unexpected number of moments");
        for(int i=1;i<=4;++i) {
            std::vector<real> u(reference.dimension());
            for(unsigned j=0;j<u.size();++j) u[j]=real(i+j)/(6+u.size());
            compare(result.sample(u,.12L),reference.sample(u,.12L));
        }
        if(p.size()<=4) compare(result.evaluate(8,.12L),reference.evaluate(8,.12L));
        if(print) {
            auto wl=f.mathematica(),tex=f.latex();
            if(wl.find("LoopSimplex")==std::string::npos || wl.find("LoopWave")==std::string::npos ||
               tex.empty() || f.cycle_expression(0).str().empty())
                throw std::runtime_error("Missing symbolic output");
            std::ostringstream code;
            f.write_cpp(code);
            if(code.str().find("integrate_formula")==std::string::npos)
                throw std::runtime_error("Missing C++ output");
            if(argc>2) {
                for(auto item:{std::make_pair(".hpp",code.str()),{".wl",wl},{".tex",tex}}) {
                    std::ofstream file(std::string(argv[2])+item.first);
                    file<<item.second;
                    if(!file) throw std::runtime_error("Output file failed");
                }
            }
        }
        std::cout<<p.size()<<" legs, "<<f.cycles()<<" cycles, "<<result.dimension()<<" variables\n"<<std::flush;
    };
    test({{A,{0,0,0,1},{0,1,0,0}},{A,{0,0,0,-1},{0,1,0,0}}});
    test({in,out,{A,{0,0,0,1.5L},{1,0,0,0}}},true);
    test({in,out,{A,{0,0,0,1.5L},{0,0,0,1.5L}}});
    const real r=1/std::sqrt(5.L);
    std::array<spinor,4> sq={{{1,0},{0,1},{2*r,r},{-r,2*r}}},an=sq;
    for(int i:{2,3}) for(auto& x:an[i]) x=-x;
    process light;
    for(unsigned j=0;j<4;++j)
        light.push_back(helicity_photon(an[j],sq[j],j<2?1:-1,(j<2?an:sq)[(j+1)%4]));
    test(light);
    const auto z=I*std::sqrt(3.L)/2.L;
    test({electron_state({-.5L,z,0,0},1,0),electron_state({-.5L,-z,0,0},1,1),
          electron_state({-.5L,0,z,0},1,0,true),electron_state({-.5L,0,-z,0},1,1,true)});
    const real w=.08L,b=(.5L-2.5L*w)/(2.5L-4*w);
    test({electron_state({1,0,0,0},1,0),electron_state({1.25L-w-b,b-w,0,.25L},1,0,true),
          {A,{.25L,0,0,.25L},{0,1,I,0}},{A,{-w,-w,0,0},{0,0,1,I}},{A,{-b,b,0,0},{0,0,1,-I}}});
    if(loop_formula({A,A,A}).cycles()!=0) throw std::runtime_error("Odd photon loop");
    try {
        loop_formula({e,E}).prepare(engine,light);
        throw std::runtime_error("Mismatched states accepted");
    } catch(const std::invalid_argument&) {}
    std::cout<<"Largest scaled difference "<<worst<<"\n";
    return 0;
} catch(const std::exception& x) {std::cerr<<x.what()<<'\n'; return 1;}
