// Independent MadLoop values appear only in this test, after sewing.
#include "sm_open_line.hpp"
#include "sm_current.hpp"
#include "model.hpp"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <sstream>
#include <stdexcept>

using namespace hepcat;
using namespace sm_loop;
using R=long double;
using C=std::complex<R>;
namespace {
std::map<std::string,R> worst;
void check(std::string what,C calc,C ref,R tol=2.e-11L) {
    const R error=std::abs(calc-ref)/std::max(1.L,std::abs(ref));
    worst[what]=std::max(worst[what],error);
    if (!(error<tol)) {
        std::cerr<<std::setprecision(16)<<what<<" calculated "<<calc<<" reference "<<ref<<'\n';
        throw std::runtime_error("Open-line mismatch");
    }
}

// A. Djouadi, hep-ph/0503172, Eqs. (2.13)-(2.15). Independent
// massive scalar width, expressed in terms of the pole Yukawa mass.
R Li2(R x) {
    R total=0,term=x;
    for (int j=1;j<=3000;++j,term*=x) {
        total+=term/(R(j)*j);
        if (std::abs(term)<1.e-19L) return total;
    }
    throw std::runtime_error("Slow reference series");
}
R reference(R b) {
    const R z=(1-b)/(1+b),L=-std::log(z),v=b*b;
    const R A=(1+v)*(4*Li2(z)+2*Li2(-z)-3*L*std::log(2/(1+b))-2*L*std::log(b))
              -3*b*std::log(4/(1-v))-4*b*std::log(b);
    return 2*(A/b+(3+34*v-13*v*v)*L/(16*b*v)+3*(7*v-1)/(8*v));
}
void inclusive(const model& sm,const open_line& h,const open_line& z) {
    ew_inputs in;
    for (const auto* line:{&h,&z}) for (const R m:{4.7L,20.L,38.L}) {
        const R M=line->scalar?in.mh:in.mz;
        in.masses[1]=m;
        in.scale=M;
        const auto p=inclusive_pair(*line,sm,M*M,in,.118L);
        const R correction=p.virtual_finite+p.soft_finite+p.real_remainder;
        if (line->scalar)
            check("scalar inclusive",correction,reference(std::sqrt(1-4*m*m/(M*M))),3.e-10L);
        for (auto scale:{.5L,1.L,2.L}) {
            in.scale=M*scale;
            const auto q=inclusive_pair(*line,sm,M*M,in,.118L,.03L);
            check("inclusive",q.virtual_finite+q.soft_finite+q.real_remainder,correction);
        }
        std::cout<<std::setprecision(10)<<(line->scalar?"h":"Z")<<" m="<<m
                 <<" B="<<p.born_width<<" V="<<p.virtual_finite<<" I="<<p.soft_finite
                 <<" R="<<p.real_remainder<<" ratio="<<p.width/p.born_width<<'\n';
    }
}

void analytic(const model& sm) {
    const auto z=sew_open_line(sm,"b","Z");
    const auto a=sew_open_line(sm,"e","A.+",fermion_sector::qed);
    ew_inputs in;
    for (const auto* line:{&z,&a}) {
        const auto x=evaluate_open_line(*line,sm,0,in,.118L);
        check("charge",x.primary.finite+x.mass*x.momentum.finite,0);
        check("magnetic",-x.mass*x.momentum.finite,2);
        check("charge pole",x.primary.single_pole,0);
        check("normalization",x.loop_factor,line==&a?in.alpha/(4*std::acos(-1.L)):.118L/(3*std::acos(-1.L)));
    }
    for (R s:{-120.L,-.01L,1.L,25.L,84.L,100.L,8100.L}) {
        const auto x=evaluate_open_line(z,sm,s,in);
        auto higher=in;
        higher.scale*=2;
        const auto y=evaluate_open_line(z,sm,s,higher);
        for (auto part:{&evaluated_line::primary,&evaluated_line::axial,&evaluated_line::momentum}) {
            const auto& u=x.*part;
            check("scale",(y.*part).finite-u.finite,std::log(4.L)*u.single_pole);
            check("UV",u.uv,0);
            if (s<4*x.mass*x.mass) check("below threshold",u.finite.imag(),0);
        }
        if (s>4*x.mass*x.mass) {
            const R beta=std::sqrt(1-4*x.mass*x.mass/s);
            check("discontinuity",x.momentum.finite.imag(),-4*x.mass*std::acos(-1.L)/(s*beta));
        }
    }
    for (const std::string field:{"u","d","c","s","t","b"}) {
        const auto f=sew_open_line(sm,field,"Z",fermion_sector::qcd,true);
        const auto v=evaluate_open_line(f,sm,16,in);
        const auto r=massless_vertex(std::log(in.scale*in.scale/16));
        check("massless",v.primary.finite.real(),r.finite);
        check("chirality",v.axial.finite,v.primary.finite);
    }
    // The soft and quasi-collinear logarithms must cancel before
    // approaching the massless inclusive width. Keep the actual small
    // masses in the spin sums and both parameter integrals.
    const R pi=std::acos(-1.L);
    for (const std::string field:{"u","d","e"}) {
        const auto sector=field=="e"?fermion_sector::qed:fermion_sector::qcd;
        const auto f=sew_open_line(sm,field,"Z",sector);
        const auto u=inclusive_pair(f,sm,in.mz*in.mz,in,.118L);
        const auto v=inclusive_pair(f,sm,in.mz*in.mz,in,.118L,.001L);
        check("light cutoff",u.width/u.born_width,v.width/v.born_width);
        check("light limit",u.width/u.born_width,
              1+(field=="e"?.75L*in.alpha:.118L)/pi,5.e-8L);
    }
    for (const std::string field:{"u","c"}) {
        const auto w=sew_open_line(sm,field,field=="u"?"d":"s","W-");
        const auto x=inclusive_transition(w,sm,in.mw*in.mw,false,in,.118L);
        const auto y=inclusive_transition(w,sm,in.mw*in.mw,false,in,.118L,.03L,192);
        check("light quadrature",x.width/x.born_width,y.width/y.born_width);
        if (field=="u") check("light limit",x.width/x.born_width,1+.118L/pi,5.e-8L);
    }
    bool rejected=false;
    try { sew_open_line(sm,"e","Z"); } catch (const std::invalid_argument&) {rejected=true;}
    if (!rejected) throw std::runtime_error("QCD exchange on a lepton");
}
}
int main(int argc,char** argv) try {
    if (argc!=3) throw std::invalid_argument("Supply the models and MadLoop CSV paths");
    const model sm(argv[1],1,"SM",4);
    analytic(sm);
    const auto h=sew_open_line(sm,"b","h"),z=sew_open_line(sm,"b","Z");
    inclusive(sm,h,z);
    const auto u=sew_open_line(sm,"u","Z",fermion_sector::qcd,true);
    const auto t=sew_open_line(sm,"t","Z"),ph=sew_open_line(sm,"t","A.+");
    const auto lz=sew_open_line(sm,"e","Z",fermion_sector::qed,true);
    const auto la=sew_open_line(sm,"e","A.+",fermion_sector::qed,true);
    std::ifstream f(argv[2]);
    std::string row;
    std::getline(f,row);
    std::map<std::string,unsigned> n;
    while (std::getline(f,row)) {
        std::replace(row.begin(),row.end(),',',' ');
        std::istringstream r(row);
        std::string kind;
        R m,E,x,mu,as,b,dd,ss,ff,d,single,finite;
        if (!(r>>kind>>m>>E>>x>>mu>>as>>b>>dd>>ss>>ff>>d>>single>>finite))
            throw std::runtime_error("Malformed virtual reference");
        ++n[kind];
        ew_inputs in;
        in.scale=mu;
        if (kind=="eett") in.masses[0]=m;
        else if (kind=="zuu") in.masses[4]=0;
        else in.masses[1]=m;
        const R s=E*E;
        auto eval=[&](const open_line& line){return evaluate_open_line(line,sm,s,in,as);};
        const auto line=eval(kind=="eett"?t:kind=="hbb"?h:kind=="zbb"?z:u);
        line_interference result;
        if (kind=="eett") {
            const auto e=eval(lz),a=eval(la),top=eval(ph);
            result=annihilation_projection(line,-x,{
                {a.primary_coupling,a.primary_coupling,top.primary_coupling,0,1},
                {e.primary_coupling+e.axial_coupling,e.primary_coupling-e.axial_coupling,
                 line.primary_coupling,line.axial_coupling,s/(s-in.mz*in.mz)}});
        } else result=decay_projection(line);
        const auto& p=result.ratio;
        const R weight=2*result.born*line.loop_factor;
        check(kind+" Born",result.born,b);
        check(kind+" UV",p.uv,0);
        check(kind+" poles",p.double_pole.real(),d);
        check(kind+" poles",p.single_pole.real(),single);
        check(kind+" poles",weight*p.double_pole.real(),dd);
        check(kind+" poles",weight*p.single_pole.real(),ss);
        check(kind+" finite",p.finite.real(),finite,2.e-11L);
        check(kind+" finite",weight*p.finite.real(),ff,2.e-11L);
        if (m) {
            const auto soft=integrated_soft_pair(std::sqrt(1-4*m*m/s),E/10,mu);
            check("massive soft cancellation",p.single_pole.real()+soft.single_pole,0);
        }
    }
    if (n!=std::map<std::string,unsigned>{{"hbb",9},{"zbb",9},{"zuu",3},{"eett",9}})
        throw std::runtime_error("Incomplete virtual reference");
    for (const auto& [k,v]:worst) std::cout<<k<<": "<<v<<'\n';
} catch (const std::exception& e) {
    std::cerr<<e.what()<<'\n';return 1;
}
