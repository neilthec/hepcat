#include "sm_real_transition.hpp"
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
        throw std::runtime_error("Mismatch in real transition");
    }
}

void angles(bool crossed) {
    // Compare the analytic moments with the unintegrated spin sum for
    // x proportional to a+b z. Use both signs of y.
    const R a=.4L,b=.22L,m=.1L,M=crossed?2.L:.4L;
    const R log1=std::log((a+b)/(a-b)), log2=std::log((1-a+b)/(1-a-b));
    const R t=crossed ? 4-2*a-log1/b : (log1+log2)/b;
    const auto exact=angular_transition_remainder(1,m,M,t);
    real_transition_weights sum{};
    constexpr unsigned count=2048;
    for (unsigned n=0;n<=count;++n) {
        const R z=2.L*n/count-1, u=a+b*z;
        const R weight=(n==0 || n==count ? 1 : n%2 ? 4 : 2)*2.L/(3*count);
        const auto r=real_transition_remainder(1,m,M,.1L*u,crossed?-.1L:.1L*(1-u));
        sum.vector+=weight*r.vector;
        sum.axial+=weight*r.axial;
    }
    close(sum.vector,exact.vector);
    close(sum.axial,exact.axial);
}

void limits() {
    for (R m:{0.L,.15L,.35L}) {
        const R x=.07L,y=.16L;
        const auto pair=real_pair(1,m,x,y);
        const auto t=real_transition(1,m,m,x,y);
        close(t.vector,3*pair.vector);
        close(t.axial,3*pair.axial);
        const auto born=real_transition_born(1,m,m);
        close(born.vector,4*(1+2*m*m));
        close(born.axial,4*(1-4*m*m));
        const auto h=angular_remainder(1,m,.49L);
        const auto u=angular_transition_remainder(1,m,m,8*std::atanh(.49L)/.49L);
        close(u.vector,3*h.vector);
        close(u.axial,3*h.axial);
    }
    const auto f=symbolic_real_transition();
    check(f.vector.str().find("s23")!=std::string::npos &&
          f.axial.mathematica().find("LoopS")!=std::string::npos &&
          f.vector.latex().size()>20,"Missing symbolic transition output");
    bool rejected=false;
    try { real_transition(1,.15L,.2L,0,.23L); }
    catch (const std::invalid_argument&) { rejected=true; }
    check(rejected,"Exact zero denominator accepted");
}

void reference(const char* models,const char* csv) {
    const hepcat::model sm(models,1,"SM",4);
    const auto current=sew_open_line(sm,"b","t","W+");
    std::ifstream in(csv);
    std::string line;
    check(bool(std::getline(in,line)),"Missing independent tree data");
    if (!line.empty() && line.back()=='\r') line.pop_back();
    check(line=="channel,mt,mb,mw,x,y,alpha_s,born","Wrong real-emission columns");
    unsigned rows[2]{};
    R worst[2]{};
    while (std::getline(in,line)) {
        if (line.empty()) continue;
        std::replace(line.begin(),line.end(),',',' ');
        std::istringstream data(line);
        std::string channel;
        R M,m,mw,x,y,alpha,ref;
        check(bool(data>>channel>>M>>m>>mw>>x>>y>>alpha>>ref),"Malformed real-emission point");
        check(channel=="wtbg" || channel=="tbwg","Unrecognized decay");
        const bool incoming=channel=="tbwg";
        check(x>0 && (incoming?y<0:y>0),"Incorrect crossing in real sample");
        ew_inputs input;
        input.masses[0]=M;
        input.masses[1]=m;
        input.mw=mw;
        const R s=mw*mw;
        const auto c=evaluate_open_line(current,sm,s,input,alpha);
        const auto real=real_transition(s,m,M,x,y);
        const auto swapped=real_transition(s,M,m,y,x);
        close(real.vector,swapped.vector);
        close(real.axial,swapped.axial);
        const auto born=real_transition_born(s,m,M);
        const R v=c.primary_coupling,a=c.axial_coupling;
        // Sum over the three quark colors and average the vector spins.
        // For top decay average its color and spin and cross one fermion.
        const R prefactor=incoming?-.5L:1.L;
        close(prefactor*(v*v*born.vector+a*a*born.axial),
              transition_projection(c,incoming).born);
        const R calc=prefactor*(4.L/3)*4*std::acos(-1.L)*alpha*
                     (v*v*real.vector+a*a*real.axial);
        close(calc,ref,5.e-10L);
        worst[incoming]=std::max(worst[incoming],std::abs(calc/ref-1));
        ++rows[incoming];

        // Soft limit at fixed direction of the emitted momentum. The
        // leading coefficient depends only on the massive two-body weight.
        const R e=1.e-9L;
        const auto soft=real_transition(s,m,M,e*x,e*y);
        const R leading=4*((s-m*m-M*M)/(x*y)-m*m/(x*x)-M*M/(y*y));
        close(e*e*soft.vector,leading*born.vector,5.e-8L);
        close(e*e*soft.axial,leading*born.axial,5.e-8L);
        const auto hard=real_transition_remainder(s,m,M,x,y);
        const R local=leading-4*(x+y)/(x*y);
        close(real.vector,hard.vector+local*born.vector);
        close(real.axial,hard.axial+local*born.axial);
    }
    check(rows[0]==27 && rows[1]==27,"Incomplete W or top MadGraph scan");
    for (unsigned i=0;i<2;++i)
        std::cout<<(i?"t -> b W+ g":"W+ -> t bbar g")<<", "<<rows[i]
                 <<" MadGraph values, maximum relative error "<<worst[i]<<'\n';
}
} // namespace

int main(int argc,char** argv) try {
    check(argc==3,"Supply the elementary model directory and real.csv");
    angles(false);
    angles(true);
    limits();
    reference(argv[1],argv[2]);
    return 0;
} catch (const std::exception& e) {
    std::cerr<<e.what()<<'\n';
    return 1;
}
