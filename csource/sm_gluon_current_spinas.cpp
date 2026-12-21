#include "sm_gluon_current.hpp"
#include "sm_linked_spinas.hpp"
#include "sm_loop_clients.hpp"
#include "sm_pair_spinas_build.hpp"

namespace hepcat::sm_loop {
namespace {
constexpr auto header=R"cpp(#pragma once
#include "sm_gluon_current_point.hpp"
#include "sm_gluon_cut.hpp"
#include <spinas.h>
#include "sm_color_spin.hpp"
#include <cmath>
#include <stdexcept>

namespace gluon_current_project {
using hepcat::sm_loop::gluon_current_point;
using grid=std::vector<std::pair<ldouble,ldouble>>;
inline std::vector<gluon_current_point> evaluate(const hepcat::model& sm,const std::string& key,
                                                  const grid& points) {
    using namespace hepcat::sm_loop;
    return evaluate_gluon_current(sm,key,points,model_ew_inputs(sm),model_alpha_s(sm));
}
inline std::array<ldouble,2> color(unsigned a,unsigned b,unsigned c) {
    using color_project::generator;
    cdouble t{};
    for (unsigned i=0;i<3;++i) for (unsigned j=0;j<3;++j) for (unsigned k=0;k<3;++k)
        t+=generator(i,j,a)*generator(j,k,b)*generator(k,i,c);
    return {4*t.real(),4*t.imag()};
}
// Contract the coherent amplitude before taking any square.
struct state {
    spinas::cvector channels;
    explicit state(const std::array<cdouble,2>& a):channels(a[0],a[1]) {}
    cdouble amp(unsigned a,unsigned b,unsigned c) const {
        const auto row=color(a,b,c);
        return row[0]*channels.get(0)+row[1]*channels.get(1);
    }
    ldouble color_sum() const {
        return gluon_current_point::color_sum({channels.get(0),channels.get(1)});
    }
};
}
)cpp";
constexpr auto driver=R"cpp(#include "gluon_current.hpp"
#include <iostream>
#include <iomanip>
int main(int argc,char** argv) {
    if (argc!=2 && argc!=5) throw std::invalid_argument("Supply models [pair energy_GeV cosine]");
    const hepcat::model sm(argv[1],1,"SM",4);
    const std::string key=argc==2?"gh":argv[2];
    const auto e=argc==2?300.L:std::stold(argv[3]),z=argc==2?.3L:std::stold(argv[4]);
    const auto p=gluon_current_project::evaluate(sm,key,{{e,z}}).at(0);
    const gluon_current_project::state h(p.helicity({-2,-2,-2,key=="gh"?0:-2}));
    std::cout<<std::setprecision(15)<<"gg -> "<<key<<" at "<<e<<" GeV, cos(theta) "<<z
             <<", averaged |M|^2 = "<<p.averaged()<<", first helicity color sum "<<h.color_sum()<<'\n';
}
)cpp";
}
void write_gluon_current_spinas(const model& sm,const std::filesystem::path& output) {
    const auto dir=output/"formulas";
    std::filesystem::create_directories(dir);
    for (std::string key:{"gA","gZ","gh"}) {
        const auto axes=fusion_axes(key);
        for (char i:axes[0]) for (char j:axes[1]) for (char h:axes[2]) for (char k:axes[3]) {
            const std::string spin{i,j,h,k};
            const auto f=sew_gluon_current(sm,key,spin);
            linked::formula(dir,key+"."+spin+".d",f.symmetric);
            linked::formula(dir,key+"."+spin+".f",f.antisymmetric);
        }
    }
    clients::gluon_current(sm,output);
}

void clients::gluon_current(const model&,const std::filesystem::path& output) {
    linked::file(output/"gluon_current.hpp")<<header;
    linked::file(output/"run.cpp")<<driver;
    linked::file(output/"CMakeLists.txt")<<pair_build::build<<R"cmake(if(NOT HEPCAT_BUILD)
    message(FATAL_ERROR "Set HEPCAT_BUILD to a HEPCAT build with HEPCAT_SM_PAIR=ON")
endif()
set(pair_loop_definition GLUON_CURRENT)
)cmake"<<pair_build::link_nlo;
}
} // namespace hepcat::sm_loop
