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

namespace zww_project {
using namespace hepcat::sm_loop;
using matrix=spinas::cmatrix;
using C=ct_value::number;
using R=long double;

inline C inner(const matrix& a,const matrix& b) {
    return (a.get(0,0)*b.get(1,1)+a.get(1,1)*b.get(0,0)
           -a.get(0,1)*b.get(1,0)-a.get(1,0)*b.get(0,1))/2.L;
}

// Frame fixed by Z at rest, W- along +z. Each spin dyad can be
// complex. Its coordinates in the continued basis use no conjugation.
class vertex {
    R e,m;
    C k;
    std::map<std::string,scalar_vector_result> values;
public:
    vertex(const hepcat::model& sm,ew_inputs in,ew_sector sector=ew_sector::full)
        : e(in.mz/2),m(in.mw),k(0,std::sqrt((m-e)*(m+e))) {
        if (!(e>0 && e<m)) throw std::invalid_argument("Require 0 < MZ < 2 MW");
        for (char a:std::string("zxy")) for (char b:std::string("Lxy")) for (char c:std::string("Lxy")) {
            std::string tag{a,b,c};
            values.emplace(tag,evaluate_vector_triplet(sew_vector_triplet(sm,tag,sector),sm,in));
        }
    }
    explicit vertex(const hepcat::model& sm):vertex(sm,model_ew_inputs(sm)) {}
    const auto& coefficients() const {return values;}
    ct_value amp(const matrix& u,const matrix& x,const matrix& y) const {
        const C i(0,1);
        const matrix X(0,1,1,0),Y(0,-i,i,0);
        const matrix axes[]={matrix(1,0,0,-1),matrix((k+e)/m,0,0,(k-e)/m),
                            matrix((k-e)/m,0,0,(k+e)/m)};
        if (!(std::abs(inner(u,matrix(2*e,0,0,2*e)))<1.e-10L*e &&
              std::abs(inner(x,matrix(e+k,0,0,e-k)))<1.e-10L*m &&
              std::abs(inner(y,matrix(e-k,0,0,e+k)))<1.e-10L*m))
            throw std::invalid_argument("Expected transverse spin dyads in the Z rest frame");
        auto weight=[&](const matrix& v,char spin,unsigned leg) {
            return -inner(v,spin=='x'?X:spin=='y'?Y:axes[leg]);
        };
        ct_value sum{};
        for (const auto& [s,r]:values) {
            const C w=weight(u,s[0],0)*weight(x,s[1],1)*weight(y,s[2],2);
            sum=sum+ct_value(w)*r.total;
        }
        return sum;
    }
};
} // namespace zww_project
)cpp";
constexpr auto driver=R"cpp(#include "zww.hpp"
#include <iomanip>
#include <iostream>
int main(int argc,char** argv) try {
    if (argc!=2) throw std::invalid_argument("Supply models");
    const hepcat::model sm(argv[1],1,"SM",4);
    const zww_project::vertex p(sm);
    std::cout<<std::setprecision(12)<<"Z W- W+ at the three poles. Amplitudes in GeV\n";
    for (const auto& [s,c]:p.coefficients())
        std::cout<<s<<"   Born "<<c.total.tree<<"   UV "<<c.total.uv
                 <<"   IR "<<c.total.ir<<"   finite "<<c.total.finite<<'\n';
} catch(const std::exception& e) {std::cerr<<e.what()<<'\n'; return 1;}
)cpp";
} // namespace

void write_vector_triplet_spinas(const model& sm,const std::filesystem::path& output) {
    const auto dir=output/"formulas";
    std::filesystem::create_directories(dir);
    for (char a:std::string("zxy")) for (char b:std::string("Lxy")) for (char c:std::string("Lxy")) {
        const auto f=sew_vector_triplet(sm,{a,b,c});
        const auto id="ZWW."+f.spin;
        linked::formula(dir,id+".tree",f.tree);
        linked::formula(dir,id+".proper",f.proper);
        linked::formula(dir,id+".ct",f.shift);
        linked::formula(dir,id+".loop",f.loop);
    }
    linked::file(output/"zww.hpp")<<client;
    linked::file(output/"run.cpp")<<driver;
    linked::file(output/"CMakeLists.txt")<<pair_build::build<<R"cmake(if(NOT HEPCAT_BUILD)
    message(FATAL_ERROR "Set HEPCAT_BUILD to a HEPCAT build with HEPCAT_SM_PAIR=ON")
endif()
set(pair_loop_definition PAIR_VECTOR_TRIPLET)
)cmake"<<pair_build::link_nlo;
}
} // namespace hepcat::sm_loop
