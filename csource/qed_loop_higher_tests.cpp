// Exercise the full recursion beyond the primitively divergent functions.
// Ward, statistics, scaling and integration tests use no higher-point input.
#include "qed_loop_amplitude.hpp"
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>

namespace {
using namespace hepcat::qed_loop;
using process=std::vector<external>;
constexpr value I{0,1};
constexpr real pi=3.141592653589793238462643383279502884L;
constexpr real strip=16*pi*pi;
void near(value x,value y,real tolerance,const char* reason) {
    if(!(std::abs(x-y)<=tolerance)) {
        std::cerr<<reason<<": "<<x<<" vs. "<<y<<'\n';
        throw std::runtime_error(reason);
    }
}
template<class F> void reject(F fn) {
    try { fn(); } catch(const std::invalid_argument&) {return;}
    throw std::runtime_error("Accepted invalid one-loop inputs");
}

// e + photon -> e + photon + photon. The electron is initially at rest.
// Solve the recoil shell for the energy v of the second final photon.
process double_compton() {
    const real w=.08L,v=(.5L-2.5L*w)/(2.5L-4*w),E=1.25L-w-v;
    return {electron_state({1,0,0,0},1,0),electron_state({E,v-w,0,.25L},1,0,true),
        {leg::photon,{.25L,0,0,.25L},{0,1,I,0}},
        {leg::photon,{-w,-w,0,0},{0,0,1,I}},
        {leg::photon,{-v,v,0,0},{0,0,1,-I}}};
}

// Below-threshold analytic configuration. Two source and two sink spinors
// are on shell. The external probe has invariant 2 and is transverse.
process two_pairs() {
    const value h=std::sqrt(3.L)/2*I;
    return {electron_state({-.5L,h,0,0},1,0),electron_state({-.5L,-h,0,0},1,1),
        electron_state({0,0,.5L*I,h},1,0,true),electron_state({0,0,.5L*I,-h},1,0,true),
        {leg::photon,{1,0,I,0},{0,1,0,0}}};
}


// Independent dimensional two-point projections, including signs, then
// use a null photon and a spin transition to extract the magnetic term.
void low_points(const hepcat::model& v,const hepcat::model& t) {
    const parameters p{1,.6L,.5L,8,3};
    const one_loop engine(v,t,p);
    const two_point bubbles(v,t,p);
    const auto r=bubbles.evaluate(5,method::dispersion).dimensional.on_shell;
    const real E=std::sqrt(5.L);
    const momentum q{E,0,0,0},minus_q{-E,0,0,0},probe{0,0,1,0};
    external e{leg::electron,q},out{leg::positron,minus_q};
    e.wave[0][0]=out.wave[0][0]=1;
    near(engine.evaluate({e,out},2),-r.B,1.e-12L,"Like two-point projection");
    e.wave[0][0]=0;
    e.wave[1][0]=1;
    near(engine.evaluate({e,out},2),-E*r.A,1.e-12L,"Unlike two-point projection");
    near(engine.evaluate({{leg::photon,q,probe},{leg::photon,minus_q,probe}},2),
         5.L*r.Pi,1.e-12L,"Transverse two-point projection");
    near(engine.evaluate({{leg::photon,q,q},{leg::photon,minus_q,q}},2),
         0,1.e-12L,"Longitudinal photon");

    const process magnetic={electron_state({1,0,0,0},1,1),
        electron_state({1,1,I,0},1,0,true),{leg::photon,{0,1,I,0},{1,0,0,1}}};
    // Reference from 45-decimal integration of
    // 2 (1-t) t^2 / (t^2 + (1-t) (lambda/m)^2) from 0 to 1.
    for(auto scale:{.5L,3.L}) {
        const one_loop small(v,t,{1,.6L,1.L/4096,8,scale});
        const auto amp=small.prepare(magnetic);
        const auto result=amp.refine(16,512,1.e-14L,1.e-9L);
        if(!result.converged) throw std::runtime_error("Soft photon quadrature");
        near(-strip*result.amplitude/(4*.6L*.6L*.6L),
             .99923493319705541314L,2.e-10L,"Magnetic moment and scale independence");
    }

    // Same helicity input in the angle/square basis as the scalar box test.
    const real h=1/std::sqrt(5.L);
    std::array<spinor,4> sqr={{{1,0},{0,1},{2*h,h},{-h,2*h}}},angle=sqr;
    for(int i:{2,3}) for(auto& x:angle[i]) x=-x;
    process light;
    for(unsigned i=0;i<4;++i)
        light.push_back(helicity_photon(angle[i],sqr[i],i<2?1:-1,
                                        (i<2?angle:sqr)[(i+1)%4]));
    near(engine.evaluate(light,10)*strip/std::pow(p.charge,4),
         .2622352481785445L,1.e-9L,"Mixed helicity photon inputs");
}

void checks(const one_loop& loop) {
    auto p=double_compton();
    auto amp=loop.prepare(p);
    if(amp.cycles()!=42 || amp.dimension()!=4) throw std::runtime_error("Wrong cycle count");
    const auto first=amp.evaluate(12)*strip;
    if(std::abs(first)<.1L) throw std::runtime_error("Trivial double Compton sample");
    auto refined=amp.refine(8,14,1.e-5L/strip,0);
    if(!refined.converged) throw std::runtime_error("Refinement failed");
    near(first,refined.amplitude*strip,2.e-8L,"Double Compton refinement");
    if(amp.refine(3,4,0,0).converged) throw std::runtime_error("False convergence");
    std::swap(p[2],p[4]);
    near(first,loop.evaluate(p,12)*strip,1.e-8L,"Double Compton Bose exchange");
    real largest=0;
    for(unsigned i=2;i<5;++i) {
        auto w=p;
        w[i].polarization=w[i].p;
        largest=std::max(largest,std::abs(loop.evaluate(w,12))*strip);
    }
    near(largest,0,1.e-8L,"Double Compton Ward contractions");

    auto q=two_pairs();
    const auto second=loop.evaluate(q,14)*strip;
    if(std::abs(second)<1) throw std::runtime_error("Trivial charged sample");
    std::swap(q[0],q[1]);
    near(second,-loop.evaluate(q,14)*strip,2.e-8L,"Fermion antisymmetry");
    q.back().polarization=q.back().p;
    near(loop.evaluate(q,14)*strip,0,2.e-8L,"Current conservation");

    // Same answer with one cycle in memory at a time, or prepared once.
    const std::vector<real> u{.27L,.35L,.45L,.52L};
    near(loop.sample(double_compton(),u),amp.sample(u),1.e-12L,"Cycle streaming");
    reject([&]{amp.sample({.1L});});
    reject([&]{amp.sample({.5L,.5L,0,.5L});});
    reject([&]{amp.evaluate(0);});
    reject([&]{amp.evaluate(2,-1);});
    reject([&]{loop.prepare({p[0],p[0]});});
    reject([&]{loop.prepare({p[0],p[1]});});
    reject([]{electron_state({1,0,0,.1L},1,0);});
    reject([]{helicity_photon({1,0},{1,0},1,{1,0});});
    std::cout<<std::setprecision(12)<<"Five-point coefficients in units e^5/(16 pi^2)\n"
             <<"double Compton "<<first<<", max Ward residual "<<largest
             <<"\ntwo pairs and one probe "<<second<<'\n';
}

} // namespace

int main(int argc,char** argv) try {
    if(argc!=2) throw std::invalid_argument("Expected model directory");
    hepcat::model v(argv[1],3,"QED",3),t(argv[1],4,"QED",4);
    low_points(v,t);
    checks(one_loop(v,t,{1,1,1,10,1}));
} catch(const std::exception& e) {
    std::cerr<<e.what()<<'\n';
    return 1;
}
