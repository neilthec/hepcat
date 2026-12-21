#include "sm_static_gluon.hpp"
#include "sm_linked_spinas.hpp"
#include "model.hpp"
#include <set>

namespace hepcat::sm_loop {
namespace {
constexpr auto header=R"cpp(#pragma once
#include "sm_static_gluon.hpp"
#include "sm_gluon_cut.hpp"
#include "sm_symbolic_inputs.hpp"
#include <spinas.h>
#include <cmath>
#include <stdexcept>

namespace static_gluon_project {
using namespace hepcat::sm_loop;
using spinas::cvector;
using spinas::cmatrix;
struct spinor {cvector left,right;};
struct amplitude {cdouble born,uv,ir,finite;};
inline cmatrix adj(const cmatrix& a) {
    return {a.get(1,1),-a.get(0,1),-a.get(1,0),a.get(0,0)};
}
// Zero-based color labels, Tr(T^a T^b) = delta_ab/2.
inline cdouble generator(unsigned row,unsigned col,unsigned a) {
    if (row>=3 || col>=3 || a>=8) throw std::invalid_argument("Expected an SU(3) color");
    if (a==2) return row==col?(row==0?.5L:row==1?-.5L:0.L):0;
    if (a==7) return row==col?(row==2?-1.L:.5L)/std::sqrt(3.L):0;
    const unsigned i=a>4?1:0,j=a<2?1:2;
    if (row==i && col==j) return (a==1 || a==4 || a==6)?cdouble(0,-.5L):cdouble(.5L);
    if (row==j && col==i) return std::conj(generator(col,row,a));
    return 0;
}
class current {
    ldouble m,g;
    static_gluon_result values;
public:
    current(const hepcat::model& sm,const std::string& field,ew_inputs in,long double alpha_s)
        :values(evaluate_static_gluon(sew_static_gluon(sm,field),sm,in,alpha_s)) {
        const auto pars=symbolic::bindings(sm,in,alpha_s);
        m=pars.at(sm.particle(field).mass);
        g=std::sqrt(4*std::acos(-1.L)*alpha_s);
    }
    current(const hepcat::model& sm,const std::string& field)
        :current(sm,field,model_ew_inputs(sm),model_alpha_s(sm)) {}
    ldouble mass() const {return m;}
    const static_gluon_result& reduced() const {return values;}

    // The outgoing row already includes its crossing phase. No complex
    // conjugation of the supplied analytic spinors is implicit.
    amplitude amp(const spinor& in,const spinor& out,const cmatrix& k,const cmatrix& a,
                  unsigned initial,unsigned final,unsigned gluon) const {
        const auto color=g*generator(final,initial,gluon);
        const auto v=color*(out.left*a*in.right+out.right*adj(a)*in.left);
        const auto w=color*(out.left*k*adj(a)*in.left+out.right*adj(k)*a*in.right)/(2*m);
        const auto& f1=values.charge_loop;
        const auto& f2=values.total;
        return {v,v*f1.uv+w*f2.uv,v*f1.ir+w*f2.ir,v*f1.finite+w*f2.finite};
    }
};
} // namespace static_gluon_project
)cpp";
constexpr auto driver=R"cpp(#include "static_gluon.hpp"
#include <iostream>
#include <iomanip>
int main(int argc,char** argv) try {
    if (argc!=2) throw std::invalid_argument("Supply the model directory");
    const hepcat::model sm(argv[1],1,"SM",4);
    std::cout<<"Field   F2 infrared pole      F2 finite coefficient       F1 loop\n";
    for (const auto& f:sm.particles()) if (f.spin2==1 && f.color==3 && f.mass!="0") {
        const static_gluon_project::current p(sm,f.name);
        const auto& v=p.reduced();
        std::cout<<f.name<<"   "<<std::setprecision(15)<<v.total.ir<<"    "
                 <<v.total.finite<<"    "<<v.charge_loop.finite<<'\n';
    }
} catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
)cpp";
} // namespace

void write_static_gluon_spinas(const model& sm,const std::filesystem::path& dir) {
    const auto folder=dir/"formulas";
    std::filesystem::create_directories(folder);
    std::set<std::string> fields;
    for (const auto& row:sm.vertices()) {
        if (row.legs.size()!=3 || row.legs[2]!="G.+") continue;
        const auto& f=sm.particle(row.legs[0]);
        if (f.spin2==1 && f.mass!="0" && f.color==3 && row.legs[1]==f.antiname)
            fields.insert(f.name);
    }
    if (fields.empty()) throw std::invalid_argument("No massive color currents");
    for (const auto& name:fields) {
        const auto f=sew_static_gluon(sm,name);
        const auto x=static_gluon_spinors(sm,f);
        linked::formula(folder,name+".born",x.born);
        linked::formula(folder,name+".loop",x.loop);
        linked::formula(folder,name+".F2",f.total);
        linked::formula(folder,name+".F1",f.charge_loop);
        linked::formula(folder,name+".vertexEW",f.vertex_ew);
        linked::formula(folder,name+".vertexQCD",f.vertex_qcd);
        linked::formula(folder,name+".ctEW",f.shift_ew);
        linked::formula(folder,name+".ctQCD",f.shift_qcd);
        linked::formula(folder,name+".photon",f.photon);
        linked::formula(folder,name+".Z",f.z);
        linked::formula(folder,name+".h",f.h);
        linked::formula(folder,name+".W",f.w);
        linked::formula(folder,name+".abelian",f.abelian);
        linked::formula(folder,name+".adjoint",f.adjoint);
    }
    linked::project(dir,"static_gluon",header,driver);
}
} // namespace hepcat::sm_loop
