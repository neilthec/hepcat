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
// Build the inverse of the radial map independently of the integrand.
// Keep the total spatial momentum zero before introducing the recoil.
event recoil(const settings& s,double photon){
    const unsigned n=s.legs.size();
    const double E=s.roots;
    const double M=std::sqrt(E*(E-2*photon));
    const double a=(E*E+int(s.legs[0]!='a')-int(s.legs[1]!='a'))/(2*E);
    const double pin=std::sqrt(a*a-int(s.legs[0]!='a'));
    event p{{{a,0,0,pin},{E-a,0,0,-pin},{0,.52,.22,-.19},
        {0,-.25,.46,.13},{0,-.27,-.68,.06}}};
    if(n>=6){
        p[4]={0,-.16,-.52,.31};
        p[5]={0,-.11,-.16,-.25};
    }
    if(n==7){
        p[5]={0,.21,-.24,-.22};
        p[6]={0,-.32,.08,-.03};
    }
    double lo=0,hi=E*4;
    auto energy=[&](unsigned j,double f){
        auto& q=p[j];
        return std::sqrt(int(s.legs[j]!='a')+f*f*(q[1]*q[1]+q[2]*q[2]+q[3]*q[3]));
    };
    for(int i=0;i<65;i++){
        double f=(lo+hi)/2,total=0;
        for(unsigned j=2;j<n;++j)total+=energy(j,f);
        if(total<M)lo=f;
        else hi=f;
    }
    for(unsigned j=2;j<n;++j){
        const double q0=energy(j,hi),qx=p[j][1]*hi;
        p[j]={((E-photon)*q0-photon*qx)/M,((E-photon)*qx-photon*q0)/M,
              hi*p[j][2],hi*p[j][3]};
    }
    p[n]={photon,photon,0,0};
    return p;
}
void higher_tests(const std::string& path,matrix& m){
    for(std::string l:{"eEaaa","eEaaaa","eEaaaaa","eEeEa","eeeeeE"}){
        settings s{l};
        if(l=="eeeeeE")s.roots=4.5;
        if(l=="eEeEa"||l=="eeeeeE")s.max_abs_cos=.95;
        const double sym=l=="eEaaaaa"?1./120:l=="eEaaaa"?1./24:l=="eEeEa"?1.:1./6;
        integrand w(path,s);
        const auto p=recoil(s,0);
        const double B=m.born(l,p);
        check(B>0&&std::abs(w(term::born,p)-sym*B)<B*1e-11,l+" factorial");
        const auto rad=recoil(s,1e-6);
        double R=m.real(l+"a",rad);
        check(R>0&&std::abs(w(term::real_subtracted,rad))<2e-4*sym*R,l+" local soft limit");
        if(l=="eEaaa"||l=="eEaaaa"||l=="eEaaaaa"){
            // For N massless final particles the volume scales as M^(2N-4).
            // Check the subtraction at a finite energy, not just its limit.
            double E=s.roots,k=.12,beta2=1-4/(E*E);
            auto r=recoil(s,k);
            double jac=std::pow(E/(E-2*k),int(l.size())-4);
            double D=4*std::acos(-1.)/s.inverse_alpha*4*beta2/(k*k)*B*jac*(1-k/(s.profile*E/2));
            check(std::abs(w(term::real_subtracted,r)/sym-m.real(l+"a",r)+D)<1e-9*D,l+" Jacobian");
            std::swap(r[2],r[l.size()]);
            check(w(term::real_subtracted,r)<=0,l+" softest sector");
        }
        const double total=w(term::two_body,p),v=w(term::finite_virtual,p);
        check(std::abs(w(term::born_integrated,p)+v-total)<1e-11*B,l+" split integration");
        s.roots*=2;s.mass=2;
        auto scaled=p;
        for(auto& q:scaled)for(double& x:q)x*=2;
        integrand u(path,s);
        check(std::abs(u(term::born,scaled)*std::pow(2.,2*int(l.size())-8)-B*sym)<1e-11*B,l+" units");
    }
    for(std::string label:{"aaaaa","aaaaaaa"}){
        settings odd{label,1,1};
        integrand odd_loop(path,odd);
        check(odd_loop(term::two_body,recoil(odd,0))==0,"charge conjugation");
    }
    reject([&]{integrand a(path,{"eEaaaaaa"});});
    reject([&]{integrand a(path,{"eEaaaa",1,2.5,137,1,.5,0});});
}

}
int main(int argc,char** argv){
    if(argc!=2)return 2;
    matrix me(argv[1]);
    higher_tests(argv[1],me);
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
