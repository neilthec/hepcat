#include "sm_scalar_vectors.hpp"
#include "sm_linked_spinas.hpp"
#include "sm_pair_spinas_build.hpp"

namespace hepcat::sm_loop {
namespace {
constexpr auto client=R"cpp(#pragma once
#include "sm_scalar_vectors.hpp"
#include <spinas.h>
#include <array>
#include <cmath>
#include <stdexcept>
#include <map>

namespace aww_project {
using namespace hepcat::sm_loop;
using matrix=spinas::cmatrix;
using C=ct_value::number;
using R=long double;

inline C inner(const matrix& a,const matrix& b) {
    return (a.get(0,0)*b.get(1,1)+a.get(1,1)*b.get(0,0)
           -a.get(0,1)*b.get(1,0)-a.get(1,0)*b.get(0,1))/2.L;
}

// q is the outgoing W- momentum. With an incoming W- of momentum p
// supply r=-p. U is the photon spin and X,Y the charged spin dyads.
class vertex {
    R m,e;
    static_vector_result f;
public:
    vertex(const hepcat::model& sm,ew_inputs in,ew_sector sector=ew_sector::full)
        :m(in.mw),e(std::sqrt(4*std::acos(-1.L)*in.alpha)),
         f(evaluate_static_vector(sew_static_vector(sm,sector),sm,in)) {}
    explicit vertex(const hepcat::model& sm):vertex(sm,model_ew_inputs(sm)) {}
    const auto& shifts() const {return f;}
    ct_value amp(const matrix& q,const matrix& r,const matrix& U,
                 const matrix& X,const matrix& Y) const {
        const auto k=q+r;
        const R tol=m*1.e-10L;
        if (!(std::abs(inner(q,q)-m*m)<tol*m && std::abs(inner(r,r)-m*m)<tol*m &&
              std::abs(inner(k,k))<tol*m && std::abs(inner(U,k))<tol &&
              std::abs(inner(X,q))<tol && std::abs(inner(Y,r))<tol))
            throw std::invalid_argument("Expected a null transfer and physical W spin dyads");
        const auto u=inner(q,U)-inner(r,U);
        const auto x=inner(X,k),y=inner(Y,k);
        return ct_value(e*inner(X,Y)*u)*(ct_value(1)+f.f1)
            +ct_value(e*(x*inner(Y,U)-y*inner(X,U)))*(ct_value(2)+f.f2)
            -ct_value(e*x*y*u/(2*m*m))*f.f3;
    }
};
} // namespace aww_project
)cpp";
constexpr auto driver=R"cpp(#include "aww.hpp"
#include <iomanip>
#include <iostream>
int main(int argc,char** argv) try {
    if (argc!=2) throw std::invalid_argument("Supply models");
    const hepcat::model sm(argv[1],1,"SM",4);
    const aww_project::vertex p(sm);
    const auto& f=p.shifts();
    std::cout<<std::setprecision(12)<<"Photon and two W poles at zero momentum transfer squared\n"
             <<"Charge shift       "<<f.f1.finite<<'\n'
             <<"Dipole shift       "<<f.dipole.finite<<'\n'
             <<"Quadrupole shift   "<<f.quadrupole.finite<<'\n';
} catch(const std::exception& e) {std::cerr<<e.what()<<'\n';return 1;}
)cpp";
} // namespace

void write_static_vector_spinas(const model& sm,const std::filesystem::path& output) {
    const auto dir=output/"formulas";
    std::filesystem::create_directories(dir);
    for (char a:std::string("tz")) for (char b:std::string("xyz")) for (char c:std::string("xyz")) {
        const auto f=sew_photon_triplet(sm,{a,b,c});
        const auto id="AWW."+f.spin;
        linked::formula(dir,id+".tree",f.tree);
        linked::formula(dir,id+".proper",f.proper);
        linked::formula(dir,id+".ct",f.shift);
        linked::formula(dir,id+".loop",f.loop);
    }
    const auto f=sew_static_vector(sm);
    linked::formula(dir,"AWW.f1",f.f1);
    linked::formula(dir,"AWW.f2",f.f2);
    linked::formula(dir,"AWW.f3",f.f3);
    linked::formula(dir,"AWW.dipole",f.dipole);
    linked::formula(dir,"AWW.quadrupole",f.quadrupole);
    linked::file(output/"aww.hpp")<<client;
    linked::file(output/"run.cpp")<<driver;
    linked::file(output/"CMakeLists.txt")<<pair_build::build<<R"cmake(if(NOT HEPCAT_BUILD)
    message(FATAL_ERROR "Set HEPCAT_BUILD to a HEPCAT build with HEPCAT_SM_PAIR=ON")
endif()
set(pair_loop_definition PAIR_STATIC_VECTOR)
)cmake"<<pair_build::link_nlo;
}
} // namespace hepcat::sm_loop
