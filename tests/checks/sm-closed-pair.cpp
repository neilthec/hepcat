// Usage: test_sm_closed_pair models tests/checks/closed-pair-reference/reference.csv
#include "model.hpp"
#include "sm_closed_pair.hpp"
#ifdef CHECK_SPINAS_CLOSED
#include "closed_pair.hpp"
#endif
#include "sm_gluon_cut.hpp"
#include "sm_triangle.hpp"
#include "sm_weak_sewing.hpp"
#include "loop_integral.hpp"
#include "validation_numeric.hpp"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <tuple>

using namespace hepcat;
using namespace hepcat::sm_loop;

namespace {
using std::string;
using R=long double;
using C=ct_value::number;
using spin=std::tuple<string,int,int,int>;
const R pi=std::acos(-1.L);
R worst{},reference_error{};
void check(bool ok,const string& why) {
    if (!ok) throw std::runtime_error(why);
}
void compare(C result,C expected,R scale,const string& why) {
    const R error=std::abs(result-expected)/scale;
    if (!(error<2.e-11L)) {
        std::cerr<<why<<" got "<<result<<" expected "<<expected<<" scaled error "<<error<<'\n';
        throw std::runtime_error("Closed pair mismatch");
    }
    worst=std::max(worst,error);
}
template<class F> void reject(F attempt) {
    try {attempt();} catch (const std::invalid_argument&) {return;}
    throw std::runtime_error("Invalid request accepted");
}

// Directly integrate the real Feynman parameter moments below threshold.
// y=abs(2u-1) resolves the small denominator around the midpoint. Split
// at successive doublings of its characteristic width near threshold.
validation::parameters moments(R s,R m,R mu) {
    const R a=m*m-s/4;
    R j{},jl{},l{};
    for (R x=0;x<1;) {
        const R end=std::min(1.L,x?2*x:std::sqrt(a)/m);
        for (auto [u,w]:loop_sewing::integral::unit_rule(64)) {
            const R y=x+(end-x)*u, b=a+s*y*y/4;
            const R d=(end-x)*w,t=std::log(mu*mu/b);
            l+=d*t;
            j+=d/b;
            jl+=d*t/b;
        }
        x=end;
    }
    return {{"LoopMassLog",std::log(mu*mu/(m*m))},{"LoopLog",l},{"LoopJ0",j},{"LoopJLog",jl}};
}

void branch_checks(const model& sm,const open_line& line,const ew_inputs& in) {
    const R m=in.masses[0],m2=m*m;
    for (R x:{0.L,.4L,1.4L,3.92L,3.9996L}) {
        const R s=x*m2;
        auto values=moments(s,m,in.scale);
        const auto triangle=soft_current_triangle(m2,m2,s,in.scale);
        compare(triangle[0],values.at("LoopJ0")/2.L,std::abs(triangle[0]),"Soft pole moment");
        compare(triangle[1],values.at("LoopJLog")/2.L,std::abs(triangle[0]),"Soft finite moment");
        const auto q=evaluate_open_line(line,sm,s,in);
        const R phi=2*std::asin(std::sqrt(x)/2);
        const R residue=x?2*(phi/std::tan(phi)-1):0;
        compare(q.primary.single_pole,residue,1+std::abs(residue),"Continued soft pole");
        compare(q.primary.finite.imag(),0,1,"Unexpected absorptive part below threshold");
    }
    reject([&]{evaluate_open_line(line,sm,4*m2,in);});
    for (R x:{4.0004L,5.L,19.L}) {
        const R chi=std::acosh(x/2-1);
        const C expected=2.L*(C(chi,-pi)/std::tanh(chi)-1.L);
        const auto q=evaluate_open_line(line,sm,x*m2,in);
        compare(q.primary.single_pole,expected,std::abs(expected),"Upper rim of timelike cut");
    }
    // The weak bW cut stays open on a real top mass shell. The bubble
    // carries +i*pi and C0 has an overall minus before the simplex.
    const R w=in.mw*in.mw,b=in.masses[1]*in.masses[1],d=m2-b-w;
    const auto loop=sewing_detail::bubble_moments(b,w,m2,in.scale*in.scale);
    compare(loop[0].value.finite.imag(),pi*std::sqrt(d*d-4*b*w)/m2,1,"bW cut");
    for (R s:{in.mh*in.mh,in.mz*in.mz}) {
        check(finite_triangle(m2,s,m2,b,w,w).imag()<0,"Missing bWW discontinuity");
        check(finite_triangle(m2,s,m2,w,b,b).imag()<0,"Missing Wbb discontinuity");
    }
}

void symbolic(const model& sm,closed_pair_formula f,const continued_vertex_result& result,
              const ew_inputs& in) {
    const R M=f.parent=="h"?in.mh:in.mz,s=M*M;
    const auto ends=massive_current_detail::evaluate_pair_ends(f.ew,sm,s,in,{},true);
    auto params=validation::model_parameters(sm);
    const auto integrals=moments(s,ends.m,in.scale);
    params.insert(integrals.begin(),integrals.end());
    Algebra a(&sm.algebra());
    auto eval=[&](const amp_expression& x){
        return validation::evaluate_scalar(a,validation_detail::import_expression(a,x),params);
    };
    for (const auto& row:result.helicities) {
        const auto x=closed_pair_helicity(f,sm,row.first,row.second);
        const R norm=std::max(1.L,std::abs(row.ew.tree));
        compare(eval(x.born),row.ew.tree,norm,"Symbolic Born");
        if (f.parent=="h" && row.first!=row.second) {
            check(x.born.str()=="0" && x.ew.str()=="0" && x.qcd.str()=="0","Scalar spin zero");
        } else {
            check(x.ew.str().find("LoopC0")!=string::npos && x.ew.str().find("LoopS")==string::npos,
                  "Unbound or missing triangle");
            check(x.qcd.mathematica().find("LoopJLog")!=string::npos &&
                  !x.qcd.latex().empty() && !x.ew.latex().empty(),"Missing symbolic export");
        }
    }

    // Bind only the weak ends numerically. Both massless exchanges
    // remain symbolic and use the independent moments above.
    const auto photon=evaluate_open_line(f.ew.photon->vertex,sm,s,in);
    int count=0;
    auto slot=[&](C value) {
        const auto name="BoundWeak"+std::to_string(++count);
        params[name]=value;
        return amp_expression(a,a.atom(name),{"0","0","0"});
    };
    for (bool right:{false,true}) {
        const auto& end=right?ends.right:ends.left;
        auto& x=right?f.ew.right:f.ew.left;
        const auto q=decay_current_detail::attach(photon,right);
        x.vertex=slot(end.primary.finite-q.first.finite);
        x.counterterm=slot(0);
        x.momentum=slot(end.momentum.finite-q.second.finite);
    }
    for (const auto& row:result.helicities) {
        const auto x=closed_pair_helicity(f,sm,row.first,row.second);
        const R norm=std::max(1.L,std::abs(row.ew.tree));
        for (R pole:{-3.L,2.L}) {
            params["LoopEpsilon"]=1/pole;
            compare(eval(x.ew),row.ew.finite+pole*row.ew.ir,norm,"EW projection");
            compare(eval(x.qcd),row.qcd.finite+pole*row.qcd.ir,norm,"QCD projection");
        }
    }
}

void signed_replay(const string& path,const std::map<spin,closed_pair_spin>& points,R mz) {
    std::ifstream file(path);
    string line;
    check(bool(std::getline(file,line)) &&
          line=="parent,field,mu,h1,h2,group,born_re,born_im,uv_re,uv_im,ir_re,ir_im,re,im",
          "Missing Feynman table or unexpected columns");
    std::set<std::pair<spin,string>> seen;
    while (std::getline(file,line)) {
        std::replace(line.begin(),line.end(),',',' ');
        std::istringstream row(line);
        string parent,field,group;
        R mu;
        int h,j;
        check(bool(row>>parent>>field>>mu>>h>>j>>group) && field=="t" &&
              (group=="ew" || group=="qcd"),"Malformed Feynman projection");
        const int scale=mu>1.5L*mz?2:1;
        compare(mu,scale*mz,mz,"Reference scale");
        const spin state{parent,scale,h,j};
        check(seen.emplace(state,group).second,"Repeated spin or coupling order");
        const auto& x=points.at(state);
        const auto& loop=group=="ew"?x.ew:x.qcd;
        const R norm=std::max(1.L,std::abs(x.ew.tree));
        for (auto value:{x.ew.tree,loop.uv,loop.ir,loop.finite}) {
            R re,im;
            check(bool(row>>re>>im),"Missing Feynman coefficient");
            compare(value,{re,im},norm,line);
            reference_error=std::max(reference_error,std::abs(value-C(re,im))/norm);
        }
        check((row>>std::ws).eof(),"Unexpected Feynman coefficient");
    }
    check(seen.size()==32,"Incomplete signed Feynman comparison");
}

} // namespace

int main(int argc,char** argv) try {
    check(argc==3,"Supply models and the closed pair reference CSV");
    const model sm(argv[1],1,"SM",4);
    const auto input=model_ew_inputs(sm);
    const auto strong=model_alpha_s(sm);
    std::map<spin,closed_pair_spin> points;
    for (const string parent:{"h","Z"}) {
        const auto formula=sew_closed_pair(sm,parent,"t");
        check(formula.qcd && formula.ew.photon,"Missing exchange");
        reject([&]{evaluate_massive_current(formula.ew,sm,input);});
        reject([&]{sew_decay_current(sm,parent,"t","T");});
        reject([&]{closed_pair_helicity(formula,sm,0,-1);});
        reject([&]{evaluate_closed_pair(formula,sm,input,0);});
        for (int n:{1,2}) {
            auto in=input;
            in.scale*=n;
#ifdef CHECK_SPINAS_CLOSED
            const closed_project::vertex v(sm,parent,"t",in.scale);
            continued_vertex_result r;
            for (int i:{-1,1}) for (int j:{-1,1}) {
                const int spin=sm.particle(parent).spin2;
                const int m=spin?i-j:0;
                const auto x=v.amp(m,i,j,closed_project::direction(1));
                R sum=0;
                for (int h=-spin;h<=spin;h+=2) {
                    auto y=v.amp(h,i,j,closed_project::direction(-.2L,.7L));
                    sum+=std::norm(y.ew.tree)+std::norm(y.ew.finite)+std::norm(y.qcd.finite);
                }
                auto expected=std::norm(x.ew.tree)+std::norm(x.ew.finite)+std::norm(x.qcd.finite);
                compare(sum,expected,std::max(1.L,expected),"Rotated spin basis");
                r.helicities.push_back(x);
            }
#else
            const auto r=n==1?evaluate_closed_pair(formula,sm):evaluate_closed_pair(formula,sm,in,strong);
#endif
            if (n==1) symbolic(sm,formula,r,in);
            check(r.helicities.size()==4,"Expected four spin pairs");
            for (const auto& x:r.helicities) {
                check(x.qcd.tree==C{},"Double counting the Born coefficient");
                check(points.emplace(spin{parent,n,x.first,x.second},x).second,"Duplicate spin");
            }
        }
        if (parent=="Z") branch_checks(sm,*formula.qcd,input);
    }
    reject([&]{sew_closed_pair(sm,"A.+","t");});
    reject([&]{sew_closed_pair(sm,"h","T");});
    reject([&]{sew_closed_pair(sm,"Z","ne");});
    const auto lepton=sew_closed_pair(sm,"Z","l");
    reject([&]{evaluate_closed_pair(lepton,sm);});
    auto heavy=input;
    heavy.masses[8]=70;
    const auto l=evaluate_closed_pair(lepton,sm,heavy,0);
    for (const auto& x:l.helicities) {
        check(std::abs(x.ew.tree)>0 && x.qcd.finite==C{},"Heavy lepton channel");
        compare(x.ew.uv,0,std::abs(x.ew.tree),"Heavy lepton UV");
    }
    signed_replay(argv[2],points,input.mz);
    std::cout<<"32 signed Feynman rows, maximum scaled difference "<<reference_error
             <<", maximum over all checks "<<worst<<'\n';
} catch (const std::exception& e) {
    std::cerr<<e.what()<<'\n';
    return 1;
}
