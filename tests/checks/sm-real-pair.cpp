#include "sm_real_pair.hpp"
#include "sm_open_line.hpp"
#include "model.hpp"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>

namespace {
using namespace hepcat::sm_loop;
using R=long double;
void check(bool ok,const char* message) { if (!ok) throw std::runtime_error(message); }
void close(R a,R b,R tol=2.e-11L) {
    if (!(std::abs(a-b)<=tol*std::max(1.L,std::abs(b)))) {
        std::cerr<<"Computed "<<a<<", expected "<<b<<", residual "<<a-b<<'\n';
        throw std::runtime_error("Mismatch in real open pair");
    }
}
void angular_check() {
    // Independent composite Simpson quadrature of the local remainder.
    const R m=.1L;
    for (R v:{0.L,.27L,.72L,.92L}) {
        const auto exact=angular_remainder(1,m,v);
        const R t=1-4*m*m/(1-v*v);
        real_pair_weights numeric{};
        constexpr unsigned count=4096;
        for (unsigned n=0;n<=count;++n) {
            const R z=2.L*n/count-1;
            const R weight=(n==0 || n==count ? 1 : n%2 ? 4 : 2)*2.L/(3*count);
            const auto f=real_pair_remainder(1,m,t*(1-v*z)/2,t*(1+v*z)/2);
            numeric.scalar+=weight*f.scalar;
            numeric.vector+=weight*f.vector;
            numeric.axial+=weight*f.axial;
        }
        close(numeric.scalar,exact.scalar,1.e-10L);
        close(numeric.vector,exact.vector,1.e-10L);
        close(numeric.axial,exact.axial,1.e-10L);
    }
}

void limits() {
    // Both circularly coupled currents give the same vector result at zero mass.
    for (R x:{.07L,.18L,.51L}) for (R y:{.1L,.24L}) {
        const auto light=real_pair(1,0,x,y);
        const R expected=8*((1-x)*(1-x)+(1-y)*(1-y))/(3*x*y);
        close(light.vector,expected);
        close(light.axial,expected);
    }
    for (R mass:{.05L,.22L,.41L}) {
        const auto a=real_pair(1,mass,.15L,.09L), b=real_pair(1,mass,.09L,.15L);
        const auto c=real_pair(100,mass*10,15,9);
        close(a.scalar,b.scalar);
        close(a.vector,b.vector);
        close(a.axial,b.axial);
        close(a.scalar,c.scalar);
        close(a.vector,c.vector);
        close(a.axial,c.axial);
        const R beta=std::sqrt(1-4*mass*mass), angle=.41L;
        const R e=1.e-8L, x=e*(1-beta*angle), y=e*(1+beta*angle);
        const auto soft=real_pair(1,mass,x,y);
        const auto hard=real_pair_remainder(1,mass,x,y);
        close(hard.scalar,4*(x+y)*(x+y)/(x*y));
        close(hard.vector,8*(x*x+y*y)/(3*x*y));
        close(hard.axial,hard.vector+16*mass*mass*(x+y)*(x+y)/(3*x*y));
        const auto f=real_pair_remainder(1,mass,.15L,.09L);
        const R t=.15L+.09L, xy=.15L*.09L;
        const R eikonal=4*(xy*(1-t)-mass*mass*t*t)/(xy*xy);
        close(a.scalar-f.scalar,eikonal*2*beta*beta);
        close(a.vector-f.vector,eikonal*4*(1+2*mass*mass)/3);
        close(a.axial-f.axial,eikonal*4*beta*beta/3);
        const R weight=soft_pair_weight(beta,angle);
        close(soft.scalar*e*e,weight*2*beta*beta,1.e-6L);
        close(soft.vector*e*e,weight*4*(1+2*mass*mass)/3,1.e-6L);
        close(soft.axial*e*e,weight*4*beta*beta/3,1.e-6L);
    }
    const auto symbolic=symbolic_real_pair();
    check(symbolic.scalar.str().find("s13")!=std::string::npos &&
          symbolic.vector.mathematica().find("LoopS")!=std::string::npos &&
          symbolic.axial.latex().size()>20,"Missing symbolic real-pair output");
    bool rejected=false;
    try { real_pair(1,.45L,.24L,.17L); }
    catch (const std::invalid_argument&) { rejected=true; }
    check(rejected,"Unphysical event accepted");
}

void reference(const char* models,const char* csv) {
    const hepcat::model sm(models,1,"SM");
    const auto scalar=sew_open_line(sm,"b","h"), neutral=sew_open_line(sm,"b","Z");
    std::ifstream in(csv);
    std::string line;
    check(bool(std::getline(in,line)),"Missing independent tree data");
    if (!line.empty() && line.back()=='\r') line.pop_back();
    check(line=="channel,mass,energy,s13,s23,alpha_s,born","Wrong real-emission columns");
    unsigned rows[2]{};
    R worst[2]{};
    while (std::getline(in,line)) {
        if (line.empty()) continue;
        std::replace(line.begin(),line.end(),',',' ');
        std::istringstream data(line);
        std::string channel;
        R m,energy,x,y,alpha,ref;
        check(bool(data>>channel>>m>>energy>>x>>y>>alpha>>ref),"Malformed real-emission point");
        check(channel=="hbbg" || channel=="zbbg","Unrecognized source");
        const bool vector=channel=="zbbg";
        ew_inputs input;
        input.masses[1]=m;
        const auto current=evaluate_open_line(vector?neutral:scalar,sm,energy*energy,input,alpha);
        const auto real=real_pair(energy*energy,m,x,y);
        const R v=current.primary_coupling,a=current.axial_coupling;
        const R calc=16*std::acos(-1.L)*alpha*
            (vector?v*v*real.vector+a*a*real.axial:v*v*real.scalar);
        close(calc,ref,5.e-10L);
        worst[vector]=std::max(worst[vector],std::abs(calc/ref-1));
        ++rows[vector];
    }
    check(rows[0]==9 && rows[1]==9,"Incomplete scalar or vector MadGraph data");
    for (unsigned i=0;i<2;++i)
        std::cout<<(i?"Z":"h")<<" -> b bbar g, "<<rows[i]
                 <<" MadGraph values, maximum relative error "<<worst[i]<<'\n';
}
} // namespace

int main(int argc,char** argv) try {
    check(argc==3,"Supply the elementary model directory and real.csv");
    angular_check();
    limits();
    reference(argv[1],argv[2]);
    return 0;
} catch (const std::exception& e) {
    std::cerr<<e.what()<<'\n';
    return 1;
}
