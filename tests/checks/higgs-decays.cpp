// Independent functional checks of the integrated decay rates and helicities.
// A. Djouadi, hep-ph/0503172, Eqs. (2.53)-(2.56), using the same
// alpha/(2 pi v) normalization for both photon final states.
#include "higgs_decay.hpp"
#include "higgs_top.hpp"
#include "higgs_vector.hpp"
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>

namespace {
using namespace hepcat::sm_loop;
using real=long double;
using value=std::complex<real>;
const real pi=std::acos(-1.L);

void close(value a,value b,real tol=2.e-10L) {
    if (!(std::abs(a-b)<=tol)) {
        std::cerr<<"Expected "<<b<<", got "<<a<<'\n';
        throw std::runtime_error("Higgs decay comparison failed");
    }
}

std::pair<value,value> fg(real tau) {
    if (tau>=1) {
        const auto x=std::asin(1/std::sqrt(tau));
        return {x*x,std::sqrt(tau-1)*x};
    }
    const value x{std::acosh(1/std::sqrt(tau)),-pi/2};
    return {-x*x,std::sqrt(1-tau)*x};
}

value vector_ref(real mh,real mz,real mw) {
    const real tau=4*mw*mw/(mh*mh), lambda=4*mw*mw/(mz*mz);
    const auto [f,g]=fg(tau);
    const auto [fl,gl]=fg(lambda);
    const real d=tau*lambda/(tau-lambda);
    const value i1=d/2 + d*d*((f-fl)/2.L + (g-gl)/lambda);
    const value i2=-d*(f-fl)/2.L;
    const real tangent2=(mz/mw)*(mz/mw)-1;
    return 4*(3-tangent2)*i2+((1+2/tau)*tangent2-5-2/tau)*i1;
}

void run(const hepcat::model& model) {
    const higgs_inputs p;
    real worst=0,light=0;
    for (real mh:{105.L,125.L,150.L,2*p.mw,180.L,350.L,800.L}) {
        const auto w=higgs_zgamma_vector(model,mh,p.mz,p.mw);
        const auto ref=vector_ref(mh,p.mz,p.mw);
        const real c=p.mw/p.mz;
        close(w.form_factor,ref);
        close(w.weighted,ref*c/std::sqrt(1-c*c));
        close(w.minus_minus,ref);
        close(w.ward_photon,0); close(w.ward_vector,0);
        close(w.opposite,0); close(w.longitudinal,0);
        close(w.uv_residual,0,0);
        close(w.large_s_limit,2-1.L/(c*c));
        worst=std::max(worst,std::abs(w.form_factor-ref));
    }
    // Soft endpoint next to a massive Z, with no spurious 1/E_gamma.
    const auto soft=higgs_zgamma_vector(model,p.mz+1e-8L,p.mz,p.mw);
    close(soft.form_factor,higgs_zgamma_vector(model,p.mz+2e-8L,p.mz,p.mw).form_factor,2e-9L);
    struct species { const char* f; real m,charge; int colors; };
    const species particles[]={{"t",p.mt,2.L/3,3},{"b",p.mb,-1.L/3,3},
        {"c",p.mc,2.L/3,3},{"s",p.ms,-1.L/3,3},{"u",p.mu,2.L/3,3},
        {"d",p.md,-1.L/3,3},{"e",p.me,-1,1},{"m",p.mmu,-1,1},{"l",p.mtau,-1,1}};
    value photons=higgs_vector(model,p.mh,p.mw).weighted,gluons{};
    for (const auto& [f,m,Q,N]:particles) {
        const real tau=4*m*m/(p.mh*p.mh);
        const value ref=-2*tau*(1.L+(1-tau)*fg(tau).first);
        const auto a=higgs_fermion(model,f,p.mh,m,p.order);
        close(a.form_factor/ref,1);
        close(a.weighted/ref,N*Q*Q);
        light=std::max(light,std::abs(a.form_factor/ref-1.L));
        photons+=N*Q*Q*ref;
        if (N==3) {
            const auto g=higgs_fermion(model,f,p.mh,m,p.order,true);
            close(g.weighted/ref,.5L);
            gluons+=ref/2.L;
        }
    }
    std::cout<<std::setprecision(16)<<"Z gamma, max absolute W residual  "<<worst
             <<"\nTwo photons, max relative fermion residual  "<<light<<"\n";
    for (std::string name:{"aa","gg","za"}) {
        const auto a=higgs_decay(model,p,name);
        const bool gg=name=="gg", za=name=="za";
        if (a.terms.size()!=(gg?6:10)) throw std::logic_error("Missing flavor");
        if (!za) close(a.form_factor,gg?gluons:photons);
        const real coupling=gg?p.alpha_s:p.alpha;
        const real phase=za?1-p.mz*p.mz/(p.mh*p.mh):1;
        const real width=std::pow(coupling/p.vev,2)*std::pow(p.mh*phase/pi,3)
                        *std::norm(a.form_factor)/(gg?32:(za?128:256));
        close(a.width/width,1);
        std::cout<<name<<"  "<<a.form_factor<<"  "<<a.squared<<"  "<<a.width<<'\n';
    }
    auto q=p;
    q.mt=q.mb=q.mc=q.ms=q.mu=q.md=0;
    close(higgs_decay(model,q,"gg").width,0,0);
    bool rejected=false;
    try { higgs_fermion(model,"e",125,1,64,true); }
    catch (const std::invalid_argument&) { rejected=true; }
    if (!rejected) throw std::runtime_error("Accepted a color-singlet gluon coupling");
}
}
int main(int argc,char** argv) try {
    if (argc!=2) throw std::invalid_argument("Supply the models path");
    run(hepcat::model(argv[1],1,"SM"));
    return 0;
} catch (const std::exception& e) {
    std::cerr<<e.what()<<'\n'; return 1;
}
