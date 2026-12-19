// Comparison point from the loop_qcd_qed_sm MadLoop fermion boxes,
// sqrt(s)=100 GeV, cos(theta)=0.6. No phase-space or symmetry factor.
#include "sm_scattering.hpp"
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <iomanip>

namespace {
void close(double x,double ref,double tol=2e-8) {
    if (!(std::abs(x-ref)<=tol*std::abs(ref))) {
        std::cerr<<x<<" vs "<<ref<<'\n';
        throw std::runtime_error("Scattering comparison failed");
    }
}
}
int main(int argc,char** argv) try {
    if (argc!=2) throw std::invalid_argument("Supply the models path");
    using namespace hepcat;
    sm_loop::vector_scattering v(model(argv[1],1,"SM"));
    const sm_loop::vector_scattering::masses m{173,4.7,3.5,2.5,1.5,1};
    const qed_nlo::event p{{{50,0,0,50},{50,0,0,-50},{50,40,0,30},{50,-40,0,-30}}};
    const double alpha=1/132.507, strong=.118;
    auto g=v.evaluate("ggaa",p,alpha,strong,m);
    close(g.averaged,4.318638284944873e-5);
    const double ref[]={.0029515088698742215,.00011820309209905736,
      .00011820309209905736,.0001514818907779892,.00011820309209905736,
      .0019217564882561605,.000030297387424836043,.00011820309209905736};
    for (unsigned i=0;i<16;++i) close(8*std::norm(g.helicities[i]),ref[std::min(i,15-i)]);
    auto rotated=p;
    std::swap(rotated[2],rotated[3]);
    close(v.evaluate("ggaa",rotated,alpha,strong,m,true).averaged,g.averaged);
    close(v.evaluate("gaga",p,alpha,strong,m).averaged,8*g.averaged);
    close(v.evaluate("aagg",p,alpha,strong,m).averaged,64*g.averaged);
    // The longitudinal Z is a third independent final state.
    constexpr double mz=91.188, mw=80.41900244575616;
    const double k=(250*250-mz*mz)/500;
    const qed_nlo::event z{{{125,0,0,125},{125,0,0,-125},
                            {250-k,.8*k,0,.6*k},{k,-.8*k,0,-.6*k}}};
    sm_loop::vector_scattering weak(model(argv[1],1,"SM"),mz,mw);
    auto za=weak.evaluate("ggza",z,alpha,strong,m);
    close(za.averaged,1.69986382367970906e-5);
    if (za.helicities.size()!=24) throw std::runtime_error("Missing longitudinal states");
    close(8*std::norm(za.helicities[2]),64*4.85928649312318657e-7);
    close(8*std::norm(za.helicities[3]),64*7.16821933457963273e-12,2.e-6);
    auto massless=m;
    massless[2]=massless[3]=massless[4]=massless[5]=0;
    const auto light=v.evaluate("ggaa",p,alpha,strong,massless);
    close(light.averaged,4.20871575570664e-5);
    auto limit=massless;
    limit[2]=limit[3]=limit[4]=limit[5]=.0001;
    close(v.evaluate("ggaa",p,alpha,strong,limit).averaged,light.averaged,1e-6);
    std::cout<<std::setprecision(16)<<"gg -> aa  "<<g.averaged
             <<"\nFour massless quarks  "<<light.averaged<<"\n";
    return 0;
} catch (const std::exception& e) {
    std::cerr<<e.what()<<'\n'; return 1;
}
