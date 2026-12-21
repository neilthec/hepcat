#include "sm_static_spinas.hpp"
#include "sm_linked_spinas.hpp"
#include "sm_symbolic_inputs.hpp"
#include <set>
#include <stdexcept>

namespace hepcat::sm_loop {
std::vector<std::string> static_charged_fields(const model& sm) {
    std::set<std::string> fields;
    for (const auto& row:sm.vertices()) {
        if (row.legs.size()!=3 || row.legs[2]!="A.+") continue;
        const auto& f=sm.particle(row.legs[0]);
        if (f.spin2==1 && f.mass!="0" && row.legs[1]==f.antiname)
            fields.insert(f.name);
    }
    return {fields.begin(),fields.end()};
}

static_current static_spinors(const model& sm,const static_moment_formula& f) {
    Algebra a(&sm.algebra());
    symbolic::inputs d(sm,a);
    const auto& p=sm.particle(f.field);
    const auto q=d.coupling(p,p,"A.+").first;
    const auto m=d.mass(f.field);
    auto u=[&](int leg,int end,int index) {
        return a.call("LoopWave",{a.integer(leg),a.integer(1+end),a.integer(1+index)});
    };
    auto matrix=[&](const char* name,bool bar,int i,int j) {
        // adj(X) interchanges the diagonal and negates the off-diagonal.
        const int row=bar?1-j:i,col=bar?1-i:j;
        const auto x=a.call(name,{a.integer(3),a.integer(1+row),a.integer(1+col)});
        return bar && i!=j?a.mul({a.integer(-1),x}):x;
    };
    std::vector<Id> vector,magnetic;
    // With P R=mL and L' P'=m R', the two-component Gordon identity
    // turns 2m V(a) - 2 (p,a) S into k adj(a) and adj(k) a.
    for (int b:{0,1}) for (int i:{0,1}) for (int j:{0,1}) {
        vector.push_back(a.mul({u(2,b,i),matrix("LoopPolarization",b,i,j),u(1,1-b,j)}));
        for (int k:{0,1}) magnetic.push_back(a.mul({u(2,b,i),matrix("LoopP",b,i,k),
                        matrix("LoopPolarization",!b,k,j),u(1,b,j)}));
    }
    const auto factor=validation_detail::import_expression(a,f.total);
    const std::vector<std::string> masses{p.mass,p.mass,"0"};
    return {{a,a.mul({q,a.add(vector)}),masses},
            {a,a.mul({q,a.exact(mpq_class(1,2)),a.pow(m,-1),factor,a.add(magnetic)}),masses}};
}

namespace {
constexpr auto header=R"cpp(#pragma once
#include "sm_static_spinas.hpp"
#include "sm_symbolic_inputs.hpp"
#include <spinas.h>
#include <stdexcept>

namespace static_project {
using namespace hepcat::sm_loop;
using spinas::cvector;
using spinas::cmatrix;
struct spinor { cvector left,right; };
struct amplitude {cdouble born,loop;};
inline cmatrix adj(const cmatrix& a) {
    return {a.get(1,1),-a.get(0,1),-a.get(1,0),a.get(0,0)};
}
class current {
    long double m,q;
    static_moment_result values;
public:
    current(const hepcat::model& sm,const std::string& field)
        :values(evaluate_static_moment(sew_static_moment(sm,field),sm)) {
        hepcat::Algebra a(&sm.algebra());
        const symbolic::inputs d(sm,a);
        const auto& p=sm.particle(field);
        const auto pars=hepcat::validation::model_parameters(sm);
        m=hepcat::validation::evaluate_scalar(a,d.mass(field),pars).real();
        q=hepcat::validation::evaluate_scalar(a,d.coupling(p,p,"A.+").first,pars).real();
    }
    long double mass() const {return m;}
    long double charge() const {return q;}
    const static_moment_result& reduced() const {return values;}

    // R and L solve P R=m L. The outgoing row obeys L' P'=m R'.
    // Supply k=P'-P null, transverse a. No conjugation is implicit.
    amplitude amp(const spinor& in,const spinor& out,const cmatrix& k,const cmatrix& a) const {
        const auto v=out.left*a*in.right+out.right*adj(a)*in.left;
        const auto w=out.left*k*adj(a)*in.left+out.right*adj(k)*a*in.right;
        return {q*v,q*values.total*w/(2*m)};
    }
};
} // namespace static_project
)cpp";
constexpr auto driver=R"cpp(#include "moment.hpp"
#include <iostream>
#include <iomanip>
int main(int argc,char** argv) try {
    if (argc!=2) throw std::invalid_argument("Supply the model directory");
    const hepcat::model sm(argv[1],1,"SM",4);
    std::cout<<"Field   F2(0) with QCD    renormalized charge shift\n";
    for (const auto& f:hepcat::sm_loop::static_charged_fields(sm)) {
        const static_project::current p(sm,f);
        std::cout<<f<<"  "<<std::setprecision(15)<<p.reduced().total
                 <<"    "<<p.reduced().charge_loop<<'\n';
    }
} catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
)cpp";
}

void write_static_spinas(const model& sm,const std::filesystem::path& dir) {
    const auto folder=dir/"formulas";
    std::filesystem::create_directories(folder);
    const auto fields=static_charged_fields(sm);
    if (fields.empty()) throw std::invalid_argument("No massive electromagnetic currents");
    for (const auto& name:fields) {
        const auto f=sew_static_moment(sm,name);
        const auto x=static_spinors(sm,f);
        linked::formula(folder,name+".born",x.born);
        linked::formula(folder,name+".loop",x.loop);
        linked::formula(folder,name+".F2",f.total);
        linked::formula(folder,name+".charge",f.charge_loop);
        linked::formula(folder,name+".vertex",f.charge_vertex);
        linked::formula(folder,name+".ct",f.charge_counterterm);
        linked::formula(folder,name+".photon",f.photon);
        if (sm.particle(name).color!=1) linked::formula(folder,name+".gluon",f.gluon);
        linked::formula(folder,name+".Z",f.z);
        linked::formula(folder,name+".h",f.h);
        linked::formula(folder,name+".Wf",f.w_fermion);
        linked::formula(folder,name+".Wv",f.w_vector);
    }
    linked::project(dir,"moment",header,driver);
}
} // namespace hepcat::sm_loop
