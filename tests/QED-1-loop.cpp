// From the HEPCAT root:
// cmake -S csource -B tests/results/loop-build -DCMAKE_BUILD_TYPE=Release
// cmake --build tests/results/loop-build --target hepcat-qed-loop -j2
// tests/results/loop-build/hepcat-qed-loop models
// All invariants in m^2. The example sets e^2/(16 pi^2) = 1 to print
// loop coefficients without their common factor, not a physical charge.
#include "qed_loop_amplitude.hpp"
#include <stdexcept>
#include <string>
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
using namespace hepcat::qed_loop;

// Compare all three coefficients, including their imaginary parts.
real difference(const coefficients& a,const coefficients& b) {
    return std::max({std::abs(a.A-b.A),std::abs(a.B-b.B),std::abs(a.Pi-b.Pi)});
}

// Each external state is an incoming wave. Use an outgoing electron
// row with crossed momentum for a physical final-state electron.
namespace {
constexpr value I{0,1};
using states=std::vector<external>;
constexpr real pi=3.141592653589793238462643383279502884L;

states light_by_light(const std::string& helicities) {
    // s = 1, t = -1/5, u = -4/5. Choose the next photon as reference.
    const real r=1/std::sqrt(5.L);
    const std::array<spinor,4> square={{{1,0},{0,1},{2*r,r},{-r,2*r}}};
    auto angle=square;
    for(auto j:{2,3}) for(auto& x:angle[j]) x=-x;
    states photons;
    for(unsigned j=0;j<4;++j) {
        const int h=helicities[j]=='+'?1:-1;
        const auto ref=(h>0?angle:square)[(j+1)%4];
        photons.push_back(helicity_photon(angle[j],square[j],h,ref));
    }
    return photons;
}

void amplitudes(const hepcat::model& vertices,const hepcat::model& trees) {
    // Setting e=m=1 here lets us remove the common factor 1/(16 pi^2)
    // from every result. Keep the regulator explicit for every group.
    constexpr real strip=16*pi*pi;
    const one_loop loop(vertices,trees,{1,1,.5L,8,1});
    std::cout<<std::defaultfloat<<std::setprecision(12)
             <<"\nAmputated one-loop terms, including the sign and on-shell subtractions\n"
             <<"Units e^n/(16 pi^2), m = 1, lambda = 1/2\n";
    auto show=[&](const std::string& name,const states& legs,unsigned order,real step=0) {
        const auto amp=loop.prepare(legs);
        const auto check=amp.refine(order,order+6,1.e-7L/strip,1.e-9L,step);
        std::cout<<"  "<<std::left<<std::setw(24)<<name<<"  "<<std::setw(3)<<amp.cycles()
                 <<(amp.cycles()==1?" cycle    ":" cycles   ")<<strip*check.amplitude<<"  change "<<strip*check.change<<'\n';
        if(!check.converged) throw std::runtime_error("Refine quadrature for "+name);
    };

    // Probe the proper functions at s=0 and -1, the subtracted vertex at
    // q^2=-9/4, and the charge-conjugation cancellation for three photons.
    external source{leg::electron,{}},sink{leg::positron,{}};
    source.wave[0][0]=sink.wave[0][0]=1;
    show("Electron, like ends",{source,sink},4);
    const external a{leg::photon,{0,0,0,1},{0,1,0,0}};
    const external b{leg::photon,{0,0,0,-1},{0,1,0,0}};
    show("Photon at s=-1",{a,b},4);
    show("Vertex, time probe",{electron_state({1.25L,0,0,-.75L},1,0),
        electron_state({1.25L,0,0,.75L},1,0,true),{leg::photon,{0,0,0,1.5L},{1,0,0,0}}},16);
    show("Three photons",{a,b,{leg::photon,{},{0,0,1,0}}},4);

    const real c=1/std::sqrt(2.L);
    const states compton={electron_state({1,0,0,0},1,0),
        electron_state({1.05L,-.2L,0,.25L},1,0,true),
        {leg::photon,{.25L,0,0,.25L},{0,c,I*c,0}},
        {leg::photon,{-.2L,-.2L,0,0},{0,0,-I*c,-c}}};
    show("Compton ++",compton,16);
    const real E=std::sqrt(1.75L),h=std::sqrt(.75L),z=-.35L*h,x=std::sqrt(h*h-z*z);
    show("Electron scattering",{electron_state({E,0,0,h},1,0),
        electron_state({E,0,0,-h},1,1),electron_state({E,x,0,z},1,0,true),
        electron_state({E,-x,0,-z},1,1,true)},52,3.5L);
    for(auto word:{"++++","+++-","++--"})
        show(std::string("Four photons ")+word,light_by_light(word),10);

    // At this complex three-point configuration the spin transition
    // projects out 2 F2(0). Its limiting value is alpha/(2 pi) for F2.
    const states magnetic={electron_state({1,0,0,0},1,1),
        electron_state({1,1,I,0},1,0,true),{leg::photon,{0,1,I,0},{1,0,0,1}}};
    std::cout<<"\nMagnetic form factor, approaching F2(0) / (alpha/(2 pi)) = 1\n";
    for(real l:{.5L,1.L/32,1.L/512,1.L/4096}) {
        one_loop regulated(vertices,trees,{1,1,l,8,1});
        auto amp=regulated.prepare(magnetic);
        auto r=amp.refine(16,512,1.e-10L/strip,1.e-9L);
        std::cout<<"  lambda/m = "<<l<<"   F2 ratio = "<<-strip*r.amplitude.real()/4
                 <<"   Gauss order "<<r.order<<'\n';
        if(!r.converged) throw std::runtime_error("Unresolved magnetic form factor");
    }
}
} // namespace

int main(int argc, char** argv) try {
    const auto folder=argc>1?argv[1]:"models";
    const hepcat::model vertices(folder,3,"QED",3), trees(folder,4,"QED",4);
    const parameters p{1,4*std::acos(-1.L),0.25L,8,1};
    const two_point loop(vertices,trees,p);
    std::cout<<std::setprecision(10)
             <<"One massive charged species. Coefficients in units e^2/(16 pi^2)\n"
             <<"m = 1, lambda = 1/4, M = 8, mu = 1\n"
             <<"Renormalized upper boundary values (real, imaginary)\n";
    real bare=0, renormalized=0, pole=0, pv=0, ct=0, discontinuity=0, scheme=0;
    for(real s : {-8.L,-1.L,0.L,1.L,1.5625L,2.L,4.L,5.L,9.L}) {
        std::cout<<"\ns/m^2 = "<<s<<'\n';
        result first{};
        for(auto method:{method::sewing,method::dispersion}) {
            auto answer=loop.evaluate(s,method);
            const auto& d=answer.dimensional;
            const auto cdr=loop.evaluate(s,method,spin_scheme::conventional).dimensional;
            scheme=std::max(scheme,difference(d.on_shell,cdr.on_shell));
            if(method==method::sewing) first=answer;
            else {
                const auto& a=first.dimensional;
                bare=std::max(bare,difference(a.finite,d.finite));
                pole=std::max(pole,difference(a.pole,d.pole));
                renormalized=std::max(renormalized,difference(a.on_shell,d.on_shell));
                pv=std::max({pv,difference(first.regulated,answer.regulated),
                             difference(first.pv_subtracted,answer.pv_subtracted)});
                ct=std::max({ct,std::abs(a.mass_shift_finite-d.mass_shift_finite),
                    std::abs(a.delta2_finite-d.delta2_finite),std::abs(a.delta3_finite-d.delta3_finite),
                    std::abs(first.mass_shift-answer.mass_shift),std::abs(first.delta2-answer.delta2),
                    std::abs(first.delta3-answer.delta3)});
                const auto cut=loop.cut(s);
                const real pi=std::acos(-1.L);
                discontinuity=std::max(discontinuity,difference(cut,
                  {a.finite.A.imag()/pi,a.finite.B.imag()/pi,a.finite.Pi.imag()/pi}));
            }
            std::cout<<(method==method::sewing?"  spinor sewing  ":"  tree dispersion")
                     <<"  A_R "<<d.on_shell.A<<"  B_R "<<d.on_shell.B<<"  Pi_R "<<d.on_shell.Pi<<'\n';
            if(s==1) {
                std::cout<<"    Dimensional reduction (pole, finite)\n"
                         <<"    dm/m ("<<d.mass_shift_pole<<", "<<d.mass_shift_finite<<")"
                         <<"  d2 ("<<d.delta2_pole<<", "<<d.delta2_finite<<")"
                         <<"  d3 ("<<d.delta3_pole<<", "<<d.delta3_finite<<")\n"
                         <<"    Conventional dimensional regularization (finite)\n"
                         <<"    dm/m "<<cdr.mass_shift_finite<<"  d2 "<<cdr.delta2_finite
                         <<"  d3 "<<cdr.delta3_finite<<'\n'
                         <<"    Finite Pauli-Villars regulator: dm/m "<<answer.mass_shift
                         <<"  d2 "<<answer.delta2<<"  d3 "<<answer.delta3<<'\n';
            }
        }
    }
    std::cout<<std::scientific<<"\nMaximum absolute differences on this grid\n"
             <<"  Dimensional poles          "<<pole<<"\n  Finite coefficients        "<<bare
             <<"\n  On-shell subtracted        "<<renormalized
             <<"\n  DRED vs. CDR on shell      "<<scheme
             <<"\n  Counterterms               "<<ct
             <<"\n  Pauli-Villars coefficients "<<pv
             <<"\n  Imaginary parts / pi       "<<discontinuity<<"\n";
    std::cout<<"\nHeavy regulator removal at s/m^2 = -1, finite PV vs. dimensional reduction\n";
    for(real M:{8.L,32.L,128.L,512.L}) {
        auto par=p;
        par.pv_mass=M;
        auto a=two_point(vertices,trees,par).evaluate(-1,method::sewing);
        std::cout<<"  M/m = "<<M<<"  max absolute difference = "
                 <<difference(a.pv_subtracted,a.dimensional.on_shell)<<'\n';
    }
    amplitudes(vertices,trees);
    return std::max({bare,pole,renormalized,ct,pv,discontinuity,scheme})<1.e-8L?0:1;
} catch(const std::exception& e) {
    std::cerr<<"QED one-loop calculation failed: "<<e.what()<<'\n';
    return 1;
}
