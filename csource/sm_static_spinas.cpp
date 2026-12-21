#include "sm_static_spinas.hpp"
#include "sm_static_kernel.hpp"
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
    return static_detail::project(sm,f.field,"A.+",f.charge_loop,f.total);
}

namespace {
constexpr auto header=R"cpp(#pragma once
#include "sm_static_spinas.hpp"
#include "sm_static_kernel.hpp"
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
