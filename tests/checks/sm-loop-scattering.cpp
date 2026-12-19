// MadLoop, loop_qcd_qed_sm at cos(theta)=0.6. Energies 100, 250 and
// 400 GeV. No phase-space or symmetry factor. See sm-loop-madloop/README.md.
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
    const auto pair=[&](const std::string& legs,double mass,double e,unsigned spins,
                        double reference) {
        const auto q=std::sqrt(e*e-mass*mass);
        const qed_nlo::event point{{{e,0,0,e},{e,0,0,-e},
                                   {e,.8*q,0,.6*q},{e,-.8*q,0,-.6*q}}};
        auto full=weak.evaluate(legs,point,alpha,strong,m);
        close(full.averaged,reference);
        if (full.helicities.size()!=spins || full.scalar_exchange.size()!=spins)
            throw std::runtime_error("Missing helicity or exchange contribution");
        // Reversing the beam order exchanges the two gluon labels.
        auto swapped=point;
        std::swap(swapped[0],swapped[1]);
        close(weak.evaluate(legs,swapped,alpha,strong,m,true).averaged,reference);
        return full;
    };
    auto zz=pair("ggzz",mz,125,36,1.99304370261698988e-4);
    double boxes=0;
    for (unsigned i=0;i<36;++i)
        boxes+=std::norm(zz.helicities[i]-zz.scalar_exchange[i])/32;
    close(boxes,2.09846613777769924e-4);
    auto ww=pair("ggww",mw,125,36,1.87900428198952275e-4);
    // MadLoop lists W- helicities in reverse order to W+.
    close(8*std::norm(ww.helicities[2]),64*1.14990846722915030e-5);
    close(8*std::norm(ww.helicities[0]),64*2.17467347674981683e-4);
    auto hh=pair("gghh",125,200,4,3.23997976176933418e-5);
    close(8*std::norm(hh.helicities[1]),5.3209540394907836e-5);
    if (std::abs(hh.scalar_exchange[1])>1e-14)
        throw std::runtime_error("Opposite-helicity gluons should not couple to a scalar");
    const double pq=std::sqrt(200.*200-125.*125);
    qed_nlo::event hpair{{{200,0,0,200},{200,0,0,-200},{200,pq,0,0},{200,-pq,0,0}}};
    const auto no_yukawa=weak.evaluate("gghh",hpair,alpha,strong,{});
    if (no_yukawa.averaged!=0 || no_yukawa.scalar_exchange.size()!=4)
        throw std::runtime_error("Inconsistent zero Yukawa result");
    hpair[2][0]=201;
    try {
        weak.evaluate("gghh",hpair,alpha,strong,{});
        throw std::runtime_error("Invalid momenta accepted");
    } catch (const std::invalid_argument&) {}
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
