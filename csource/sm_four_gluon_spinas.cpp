#include "sm_loop_clients.hpp"
#include "sm_four_gluon.hpp"
#include "sm_linked_spinas.hpp"
#include "sm_pair_spinas_build.hpp"

namespace hepcat::sm_loop {
void write_four_gluon_spinas(const model& sm,const std::filesystem::path& output) {
    const auto dir=output/"formulas";
    std::filesystem::create_directories(dir);
    for (char a:{'x','y'}) for (char b:{'x','y'}) for (char c:{'t','y'}) for (char d:{'t','y'}) {
        const std::string spin{a,b,c,d};
        const auto f=sew_four_gluons(sm,spin);
        for (unsigned i=0;i<3;++i) {
            const auto stem=spin+"."+four_gluon_order[i]+".";
            linked::formula(dir,stem+"born",f[i].born);
            linked::formula(dir,stem+"loop",f[i].loop);
        }
    }
    clients::four_gluon(sm,output);
}

void clients::four_gluon(const model&,const std::filesystem::path& output) {
    linked::file(output/"four_gluon.hpp")<<R"cpp(#pragma once
#include "sm_four_gluon_point.hpp"
#include <spinas.h>
#include <cmath>
#include <stdexcept>

namespace four_gluon_project {
using namespace hepcat::sm_loop;
struct process {
    four_gluon_point point;
    process(const hepcat::model& sm,long double e,long double z)
        :point(evaluate_four_gluons(sm,model_ew_inputs(sm),{{e,z}}).at(0)) {}
    explicit process(const four_gluon_point& p):point(p) {}
    four_gluon_spin amp(const std::array<int,4>& spin) const {
        for (auto h:spin) if (h!=2 && h!=-2) throw std::invalid_argument("Use +/-2 for gluon helicities");
        const ldouble n=std::sqrt(ldouble(.5));
        four_gluon_spin out{};
        for (const auto& item:point.linear) {
            cdouble w=1;
            for (int j=0;j<4;++j) {
                const cdouble y(0,(j==0 || j==3)?-n:n);
                const spinas::cmatrix rotate(n,y,-n,y);
                w*=rotate.get(spin[j]>0,item.first[j]=='y');
            }
            const std::complex<long double> z(w.real(),w.imag());
            for (auto p:{&four_gluon_spin::born,&four_gluon_spin::ir2,&four_gluon_spin::ir,&four_gluon_spin::loop})
                for (unsigned j=0;j<3;++j) (out.*p)[j]+=z*(item.second.*p)[j];
        }
        return out;
    }
    four_gluon_rate summed(const std::array<int,4>& spin) const {return color_sum(amp(spin));}
    long double finite_square(const std::array<int,4>& spin) const {
        return hepcat::sm_loop::finite_square(amp(spin));
    }
    four_gluon_rate average() const {return point.average();}
};
}
)cpp";
    linked::file(output/"run.cpp")<<R"cpp(#include "four_gluon.hpp"
#include <iostream>
#include <iomanip>
int main(int argc,char** argv) {
    if (argc!=2 && argc!=4) throw std::invalid_argument("Supply models [energy_GeV cosine]");
    const hepcat::model sm(argv[1],1,"SM",4);
    const auto e=argc==2?300.L:std::stold(argv[2]),z=argc==2?.3L:std::stold(argv[3]);
    const four_gluon_project::process p(sm,e,z);
    const auto v=p.average();
    std::cout<<std::setprecision(15)<<"gg -> gg at "<<e<<" GeV, cos(theta) "<<z
             <<"\nAveraged Born square = "<<v.born
             <<"\nAveraged 2 Re(B* V), double pole = "<<v.ir2.real()
             <<", single pole = "<<v.ir.real()<<", finite = "<<v.loop.real()<<'\n';
}
)cpp";
    linked::file(output/"CMakeLists.txt")<<pair_build::build<<R"cmake(if(NOT HEPCAT_BUILD)
    message(FATAL_ERROR "Set HEPCAT_BUILD to a HEPCAT build with HEPCAT_SM_PAIR=ON")
endif()
set(pair_loop_definition FOUR_GLUON)
)cmake"<<pair_build::link_nlo;
}
} // namespace hepcat::sm_loop
