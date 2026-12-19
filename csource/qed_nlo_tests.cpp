#include "qed_nlo.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>

using namespace hepcat::qed_nlo;

namespace {
void check(bool ok,const std::string& label){
    if(!ok) throw std::runtime_error(label);
}
template <class F> void reject(F f){
    try { f(); } catch(const std::exception&){ return; }
    throw std::runtime_error("Invalid input accepted");
}
// The tagged photon points along x in the scattering plane. Boost the
// two other particles from their pair rest frame into the incoming CM.
event make_event(const settings& s,double omega=0,double z=.28){
    auto m2=[&](int i){return s.legs[i]=='a'?0.:s.mass*s.mass;};
    const double E=s.roots,M=std::sqrt(E*(E-2*omega));
    const double a=(E*E+m2(0)-m2(1))/(2*E),b=(M*M+m2(2)-m2(3))/(2*M);
    const double p=std::sqrt(a*a-m2(0)),q=std::sqrt(b*b-m2(2)),x=q*std::sqrt(1-z*z);
    return {{{a,0,0,p},{E-a,0,0,-p},
             {(b*(E-omega)-omega*x)/M,(x*(E-omega)-omega*b)/M,0,q*z},
             {((M-b)*(E-omega)+omega*x)/M,(-x*(E-omega)-omega*(M-b))/M,0,-q*z},{omega,omega,0,0}}};
}
}
int main(int argc,char** argv){
    if(argc!=2)return 2;
    matrix me(argv[1]);
    for(std::string label:{"aaeE","eEaa","eaea","eeee","eEeE","aaaa"}){
        settings s{label};
        const bool light=label=="aaaa";
        if(light)s.roots=1;
        if(label=="eeee"||label=="eEeE")s.max_abs_cos=.8;
        integrand w(argv[1],s);
        event p=make_event(s);
        double factor=label[2]==label[3]?.5:1;
        auto v=me.evaluate(label,p);
        const double base=w(term::two_body,p);
        check(base>0&&std::abs(w(term::born,p)-factor*v.born)<base*1.e-9,label+" symmetry");
        check(std::abs(base-w.direct_two_body(term::two_body,p))<base*1.e-9,label+" interpolation");
        check(w.checks().pole_error<1.e-9,label+" pole");
        if(s.max_abs_cos<1)check(w(term::two_body,make_event(s,0,.9))==0,"acceptance");
        event bad=p;
        bad[2][0]*=1.1;
        reject([&]{w(term::two_body,bad);});
        bad[2][0]=std::numeric_limits<double>::quiet_NaN();
        reject([&]{w(term::two_body,bad);});
        if(light){
            reject([&]{w(term::real_subtracted,make_event(s,.01));});
            continue;
        }
        // d sigma_2 / d ln Delta = twice the virtual pole coefficient.
        s.profile=.25;
        integrand other(argv[1],s);
        check(std::abs(base-other(term::two_body,p)-2*factor*v.pole*std::log(2.))<1.e-9*base,
              label+" profile");
        event soft=make_event(s,1.e-5);
        const double r=factor*me.real(label+"a",soft);
        check(r>0&&std::abs(w(term::real_subtracted,soft))<.001*r,label+" local cancellation");
        std::cout<<label<<" passed\n";
    }
    reject([&]{integrand w(argv[1],{"eeee"});});
    reject([&]{integrand w(argv[1],{"aaeE",1,2});});
    reject([&]{integrand w(argv[1],{"eEee"});});
    settings s{"eaea"};
    integrand a(argv[1],s);
    const double r=a(term::real_subtracted,make_event(s,.15));
    s.mass*=2;s.roots*=2;
    integrand b(argv[1],s);
    check(std::abs(r-4*b(term::real_subtracted,make_event(s,.30)))<1.e-9*std::abs(r),"mass scaling");
    check(hepcat_nlo_init(argv[1],"bad",1,2.5,137,1,.5)!=0,"C error");
    check(std::isnan(hepcat_nlo_weight(1,nullptr)),"C failure must not yield zero");
}
