// Independent OneLOop values and quadrature checks.
// See Documentation/Source/SM-four-integral.md for the replay.
#include "sm_four_integral.hpp"
#include "loop_integral.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>

using namespace hepcat::sm_loop;
namespace {
using R=long double;
using C=std::complex<R>;
const R pi=std::acos(-1.L);
unsigned count{},rejected{};
R worst{};

void compare(C x,C ref,const char* label) {
    const auto error=std::abs(x-ref)/(ref==C{}?1.L:std::abs(ref));
    if (!(error<5.e-12L)) {
        std::cerr<<label<<" expected "<<ref<<" got "<<x<<" relative error "<<error<<'\n';
        throw std::runtime_error("Scalar box mismatch");
    }
    worst=std::max(worst,error);
    ++count;
}

void independent() {
    struct finite {R s,t,u,v,b; C ref;};
    const finite values[]={
        {-2,-4,1,1,0,{0.3888102003242295L,0}},
        {2,-1,1,1,0,{1.233700550136291L,0}},
        {4,-1,1,1,0,{2.467401100272355L,-1.4210854715202e-14L}},
        {10,-1,1,1,0,{0.5611831863798216L,1.296495747357429L}},
        {18,-2,1,4,0,{0.1952331845874994L,0.329211191400654L}},
        {-4,10,1,4,0,{-0.05800250372920689L,0.09681267238890255L}},
        {-3,10,4,4,0,{-0.01692344197300711L,0.05157255352970377L}},
        {0,-2,1,1,0,{0.6931471805599453L,0}},
        {16900,-8450,6467.215561,6467.215561,0,{2.870615199461057e-08L,-4.761897912808034e-23L}},
        {40000,-25000,8315.251344,8315.251344,0,{1.523464682671036e-08L,1.351261753533165e-08L}},
        {-8000,40000,8315.251344,8315.251344,0,{-3.777294406652149e-09L,6.923000411043064e-09L}},
        {-30000,-10000,6467.215561,6467.215561,0,{1.410498435342141e-08L,0}},
        {-10000,-30000,6467.215561,6467.215561,29929,{2.447728099143335e-09L,0}},
        {40000,-25000,6467.215561,6467.215561,29929,{3.320750373623762e-09L,4.91233257521878e-09L}},
        {-3,5,1,1,1,{-0.05800497427195166L,0.3857194039999271L}},
        {-3,0,1,1,2,{0.2493622459744249L,8.376725025770918e-15L}},
        {1,-3,1,2,4,{0.09792874905925596L,-4.828929201191858e-16L}},
        {-3,4,1,2,4,{0.254163992329928L,3.626728547108844e-15L}},
        {-10000,40000,6467,6467,29929,{5.640290325480217e-09L,7.116612546524488e-09L}},
        {-10000,20000,6467,6467,29929,{5.055638654769705e-09L,1.372767013976955e-22L}},
        {-10000,-20000,6467,6467,29929,{2.677513115267261e-09L,0}},
        {-30000,-15000,8315.251344,6467.215561,0,{9.558428133931092e-09L,0}},
        {-30000,-15000,8315.251344,6467.215561,29929,{2.071630816204378e-09L,0}},
        {50000,-15000,8315.251344,6467.215561,0,{1.170709491490346e-08L,2.033672282560269e-08L}},
        {50000,-15000,8315.251344,6467.215561,29929,{2.6803344728326e-09L,4.422247075682499e-09L}},
    };
    for (auto x:values) {
        auto result=finite_massless_box(x.s,x.t,x.u,x.v,x.b);
        compare(result,x.ref,"OneLOop D0");
        compare(finite_massless_box(x.s,x.t,x.v,x.u,x.b),result,"Opposite links");
        for (R k:{0x1p-18L,0x1p18L})
            compare(k*k*finite_massless_box(k*x.s,k*x.t,k*x.u,k*x.v,k*x.b),result,"Mass dimension");
        if (x.b==0) compare(finite_massless_box(x.s,x.t,x.u,x.v),result,"Two massless links");
    }

    struct infrared {R s,t,v; C double_pole,single,finite;};
    const infrared soft[]={
        {-2,-4,0,{.5L,0},{-.5198603854199589L,0},{-.993474043177069L,0}},
        {-1,-1,0,{4,0},{0,0},{-9.869604401089358L,0}},
        {1,-1,0,{-4,0},{0,-6.283185307179586L},{9.869604401089358L,0}},
        {-2,3,0,{-.66666666666666663L,0},{.597253156409351615L,-1.04719755119659763L},
                {1.39110073004195667L,.72586203010120087L}},
        {40000,-25000,0,{-4.e-9L,0},{4.14465316738928217e-8L,-6.28318530717958634e-9L},
                {-2.04746817367533656e-7L,6.36274997629402324e-8L}},
        {-10000,40000,0,{-1.e-8L,0},{9.90348755253612763e-8L,-1.57079632679489654e-8L},
                {-4.63319052443875808e-7L,1.44675688248309268e-7L}},
        {-2,-4,1,{0.08333333333333333L,0},{-0.2986265782046758L,0},{-0.242540913667738L,0}},
        {2,-1,1,{-1L,0},{0,-6.283185307179586L},{11.51453846793759L,-8.710344361214409L}},
        {0.5,-1,1,{2L,0},{2.772588722239781L,0},{3.289868133696452L,0}},
        {-4,10,1,{-0.02L,0},{0.1104292183572449L,-0.06283185307179587L},{0.009887521552927173L,0.1962594176707627L}},
        {0,-1,1,{1L,0},{0,0},{-1.644934066848226L,0}},
        {0,-2,1,{0.5L,0},{-0.3465735902799726L,0},{-1.113587296656619L,0}},
        {16900,-8450,6467.215561,{-1.13433950407218e-08L,0},{1.134150841547834e-07L,-7.127265305339701e-08L},{-4.301219837314102e-07L,5.756835354012232e-07L}},
        {40000,-25000,8315.251344,{-1.262437030328956e-09L,0},{1.61618695015944e-08L,-7.932125800202323e-09L},{-8.391180223213389e-08L,7.66286431352539e-08L}},
        {-8000,40000,8315.251344,{-1.532308603335973e-09L,0},{1.830289413347628e-08L,-4.81388945127273e-09L},{-9.674226116868836e-08L,4.902944861223334e-08L}},
        {-30000,-10000,6467.215561,{2.742189072064646e-09L,0},{-3.474264808717862e-08L,0},{1.855386297973834e-07L,0}},
    };
    for (auto x:soft) {
        const auto p=soft_massless_box(x.s,x.t,x.v,1);
        compare(p[0],x.double_pole,"OneLOop double pole");
        compare(p[1],x.single,"OneLOop single pole");
        compare(p[2],x.finite,"OneLOop finite");
        if (x.v==0) {
            auto crossed=soft_massless_box(x.t,x.s,0,1);
            for (int i=0;i<3;++i) compare(crossed[i],p[i],"Massless symmetry");
        }
        const auto q=soft_massless_box(x.s,x.t,x.v,20);
        const R L=std::log(400.L);
        compare(q[0],p[0],"Double pole scale law");
        compare(q[1],p[1]+L*p[0],"Single pole scale law");
        compare(q[2],p[2]+L*p[1]+L*L*p[0]/2.L,"Finite scale law");
    }
}

// Independent integration over z=r/(1-r) and x after removing
// only the linear variable. Test two points where the reference
// library can suffer from a vanishing Gram determinant.
void quadrature() {
    const auto nodes=hepcat::loop_sewing::integral::unit_rule(64);
    for (R s:{-2.L,2.L}) for (R t:{-.5L,-2.L}) for (R b:{0.L,1.L,4.L}) {
        R sum=0;
        for (auto [x,wx]:nodes) for (auto [r,wr]:nodes) {
            const auto z=r/(1-r);
            sum+=wx*wr/((1-r)*(1-r)*(1+(b-t)*z)*(1-s*x*(1-x)+(1+b)*z+b*z*z));
        }
        compare(finite_massless_box(s,t,1,1,b),sum,"Direct quadrature");
    }
    // At s=4 with equal unit squared masses Q=(2x-1)^2.
    // Integrate x first, then substitute z=(r/(1-r))^2.
    for (R t:{-1.L,-2.L,-20.L}) for (R b:{0.L,1.L,4.L}) {
        R sum=0;
        for (auto [r,wr]:nodes) {
            const R y=r/(1-r),z=y*y,k=std::sqrt((1+b)*z+b*z*z);
            sum+=wr*2*y/((1-r)*(1-r)*(1+(b-t)*z))*std::atan(1/k)/k;
        }
        compare(finite_massless_box(4,t,1,1,b),sum,"Threshold");
    }
    compare(finite_massless_box(4,-1,1,1),pi*pi/4,"Threshold series");
    compare(finite_massless_box(0,-1,1,1),1,"Coincident factors");
    compare(finite_massless_box(0,1,1,1),C(0,pi/2),"Timelike cut");
    compare(finite_massless_box(0,0,1,1,1),.5L,"Coincident massive factors");
}

void regular_moments() {
    compare(null_triangle_metric(0,1,1,1,2),std::log(2.L)/2,"C00 at zero");
    compare(null_triangle_metric(1,0,0,0,1),C(.75L,pi/4),"C00 upper cut");
    // At s=d=0 and equal nonzero masses on three links, the integrand
    // is 1/(1-Y). The section of the simplex has area (1-Y)^2/2.
    compare(null_mixed_box(0,0,1,1,1,1)[2],.25L,"mixed coincident diagonals");
    for (R delta:{0.L,1.e-14L,-1.e-14L}) {
        const auto x=null_mixed_box(1,-1+delta,0,0,0,1);
        compare(x[0],2,"massless double pole at s+d=0");
        compare(x[1],0,"massless single pole at s+d=0");
        compare(x[2],C(.5L,-3*pi/2),"massless box at s+d=0");
        compare(null_triangle_metric(delta,1,1,1,2),std::log(2.L)/2,"C00 near zero");
    }
}

void invalid() {
    auto reject=[](auto fn){
        try {fn();}
        catch (const std::invalid_argument&) {++rejected; return;}
        catch (const std::domain_error&) {++rejected; return;}
        throw std::runtime_error("Invalid or singular box accepted");
    };
    reject([]{ finite_massless_box(1,-2,0,1); });
    reject([]{ finite_massless_box(1,2,1,1); });
    reject([]{ finite_massless_box(-1,0,1,1); });
    reject([]{ finite_massless_box(-1,-2,1,1,-1); });
    reject([]{ soft_massless_box(0,-2,0,1); });
    reject([]{ soft_massless_box(1,-2,1,1); });
    reject([]{ soft_massless_box(-1,0,1,1); });
    reject([]{ soft_massless_box(-1,2,1,0); });
    reject([]{ soft_massless_box(-1,2,std::numeric_limits<R>::infinity(),1); });
}
} // namespace
int main() try {
    independent();
    quadrature();
    regular_moments();
    invalid();
    std::cout<<count<<" box and triangle checks, maximum relative error "<<worst
             <<", "<<rejected<<" invalid or singular points rejected\n";
} catch (const std::exception& e) {
    std::cerr<<e.what()<<'\n';
    return 1;
}
