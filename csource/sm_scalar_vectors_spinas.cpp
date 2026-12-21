#include "sm_scalar_vectors.hpp"
#include "sm_linked_spinas.hpp"
#include "sm_pair_spinas_build.hpp"

namespace hepcat::sm_loop {
namespace {
constexpr auto client=R"cpp(#pragma once
#include "sm_scalar_vectors.hpp"
#include <spinas.h>
#include <cmath>
#include <stdexcept>

namespace hvv_project {
using namespace hepcat::sm_loop;
using matrix=spinas::cmatrix;
using C=ct_value::number;
using R=long double;

// Bilinear dyad contraction, with no conjugation on the continued sheet.
inline C inner(const matrix& a,const matrix& b) {
    return (a.get(0,0)*b.get(1,1)+a.get(1,1)*b.get(0,0)
           -a.get(0,1)*b.get(1,0)-a.get(1,0)*b.get(0,1))/2.L;
}

class vertex {
    R h,m;
    scalar_vector_result ll,tt,pp;
public:
    vertex(const hepcat::model& sm,const std::string& v,ew_inputs in,ew_sector sector=ew_sector::full)
        :h(in.mh),m(v=="Z"?in.mz:in.mw),
         ll(evaluate_scalar_vectors(sew_scalar_vectors(sm,v,true,sector),sm,in)),
         tt(evaluate_scalar_vectors(sew_scalar_vectors(sm,v,false,sector),sm,in)),
         pp(evaluate_scalar_vectors(sew_scalar_vector_momentum(sm,v,sector),sm,in)) {}
    vertex(const hepcat::model& sm,const std::string& v):vertex(sm,v,model_ew_inputs(sm)) {}
    const scalar_vector_result& coefficient(bool longitudinal) const {return longitudinal?ll:tt;}

    const scalar_vector_result& momentum_coefficient() const {return pp;}

    // Two outgoing momenta, with their transverse polarization dyads.
    // In the CP-even model the two coefficients span the full vertex.
    ct_value amp(const matrix& q,const matrix& r,const matrix& x,const matrix& y) const {
        const R w=m*m,s=h*h;
        if (!(std::abs(inner(q,q)-w)<1.e-10L*w && std::abs(inner(r,r)-w)<1.e-10L*w &&
              std::abs(inner(q+r,q+r)-s)<1.e-10L*s && std::abs(inner(q,x))<1.e-10L*m &&
              std::abs(inner(r,y))<1.e-10L*m))
            throw std::invalid_argument("Expected three poles and transverse spin dyads");
        return ct_value(inner(x,r)*inner(y,q)/w)*pp.total-ct_value(inner(x,y))*tt.total;
    }
};
} // namespace hvv_project
)cpp";
constexpr auto driver=R"cpp(#include "hvv.hpp"
#include <iomanip>
#include <iostream>

int main(int argc,char** argv) try {
    if (argc!=2) throw std::invalid_argument("Supply models");
    const hepcat::model sm(argv[1],1,"SM",4);
    std::cout<<std::setprecision(12)<<"Two massive vector poles. Signed analytic amplitudes in GeV\n";
    for (const std::string v:{"Z","W+"}) {
        const hvv_project::vertex p(sm,v);
        for (bool l:{true,false}) {
            const auto& x=p.coefficient(l).total;
            std::cout<<v<<(l?" LL":" TT")<<"   Born "<<x.tree<<"   UV "<<x.uv
                     <<"   IR "<<x.ir<<"   finite "<<x.finite<<'\n';
        }
    }
} catch(const std::exception& e) {std::cerr<<e.what()<<'\n'; return 1;}
)cpp";
} // namespace

void write_scalar_vectors_spinas(const model& sm,const std::filesystem::path& output) {
    const auto dir=output/"formulas";
    std::filesystem::create_directories(dir);
    for (const std::string v:{"Z","W+"}) for (const std::string spin:{"LL","TT","PP"}) {
        const auto x=spin=="PP"?sew_scalar_vector_momentum(sm,v):sew_scalar_vectors(sm,v,spin=="LL");
        const std::string id=(v=="Z"?"hZZ.":"hWW.")+spin;
        linked::formula(dir,id+".tree",x.tree);
        linked::formula(dir,id+".proper",x.proper);
        linked::formula(dir,id+".ct",x.shift);
        linked::formula(dir,id+".loop",x.loop);
    }
    linked::file(output/"hvv.hpp")<<client;
    linked::file(output/"run.cpp")<<driver;
    linked::file(output/"CMakeLists.txt")<<pair_build::build<<R"cmake(if(NOT HEPCAT_BUILD)
    message(FATAL_ERROR "Set HEPCAT_BUILD to a HEPCAT build with HEPCAT_SM_PAIR=ON")
endif()
set(pair_loop_definition PAIR_SCALAR_VECTORS)
)cmake"<<pair_build::link_nlo;
}
} // namespace hepcat::sm_loop
