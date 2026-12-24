#include "sm_gluon_fusion.hpp"
#include "sm_linked_spinas.hpp"
#include "sm_loop_clients.hpp"
#include "sm_pair_spinas_build.hpp"

namespace hepcat::sm_loop {
namespace {
constexpr auto header=R"cpp(#pragma once
#include "sm_gluon_fusion_point.hpp"
#include "sm_gluon_cut.hpp"
#include <spinas.h>
#include <cmath>
#include <stdexcept>

namespace gluon_fusion_project {
struct channel : hepcat::sm_loop::gluon_fusion_kernel {
    channel(const hepcat::model& sm,const std::string& key)
        :gluon_fusion_kernel(sm,key,hepcat::sm_loop::model_ew_inputs(sm),
                             hepcat::sm_loop::model_alpha_s(sm)) {}
};
struct process {
    hepcat::sm_loop::fusion_point point;
    process(const channel& prepared,ldouble e,ldouble z):point(prepared.evaluate(e,z)) {}
    process(const hepcat::model& sm,const std::string& daughters,ldouble e,ldouble z)
        :point(hepcat::sm_loop::evaluate_gluon_fusion(sm,daughters,e,z,
              hepcat::sm_loop::model_ew_inputs(sm),hepcat::sm_loop::model_alpha_s(sm))) {}
    // The two columns carry the transverse spin basis. The scalar and
    // longitudinal slots transform trivially. No repeated integration
    // is required when changing the external spins or colors.
    cdouble amp(std::array<int,4> h,unsigned a,unsigned b) const {
        if (a>=8 || b>=8) throw std::invalid_argument("Use adjoint labels 0 through 7");
        if (a!=b) return {};
        const ldouble n=std::sqrt(.5L);
        cdouble sum{};
        for (const auto& [key,v]:point.linear) {
            cdouble term=v;
            for (unsigned j=0;j<4;++j) {
                const auto& axes=point.axes[j];
                if (axes=="h"?h[j]!=0:(h[j]!=-2 && h[j]!=2 && !(h[j]==0 && axes.size()==3)))
                    throw std::invalid_argument("Invalid helicity");
                if (key[j]=='L' || key[j]=='h') {
                    if (h[j]) term=0;
                } else if (!h[j]) term=0;
                else {
                    const cdouble y(0,(j==0||j==3)?-n:n);
                    const spinas::cmatrix rotation(n,y,-n,y);
                    term*=rotation.get(h[j]>0,key[j]=='y');
                }
            }
            sum+=term;
        }
        return sum;
    }
    ldouble amp2() const {return point.averaged();}
};
}
)cpp";
constexpr auto driver=R"cpp(#include "gluon_fusion.hpp"
#include <iostream>
#include <iomanip>

int main(int argc,char** argv) {
    if (argc!=2 && argc!=5) throw std::invalid_argument("Supply models [pair energy_GeV cosine]");
    const hepcat::model sm(argv[1],1,"SM",4);
    const std::string key=argc==2?"AA":argv[2];
    const auto e=argc==2?300.L:std::stold(argv[3]),z=argc==2?.3L:std::stold(argv[4]);
    const gluon_fusion_project::process p(sm,key,e,z);
    const auto label=key.front()=='G'?key.substr(0,key.find('G',1))+" -> "+key.substr(key.find('G',1)):
                                      "gg -> "+key;
    std::cout<<std::setprecision(15)<<label<<" at "<<e<<" GeV, cos(theta) "<<z
             <<", averaged |M|^2 = "<<p.amp2()<<'\n';
}
)cpp";
}
void write_gluon_fusion_spinas(const model& sm,const std::filesystem::path& output) {
    const auto dir=output/"formulas";
    std::filesystem::create_directories(dir);
    for (std::string pair:{"AA","AZ","Ah","Zh","ZZ","W+W-","hh"}) {
        const auto ax=fusion_axes(pair);
        for (char i:ax[0]) for (char j:ax[1]) for (char h:ax[2]) for (char k:ax[3]) {
            const std::string spin{i,j,h,k};
            const auto expr=sew_gluon_fusion(sm,pair,spin);
            linked::formula(dir,(pair=="W+W-"?"WW":pair)+"."+spin,expr.amplitude);
        }
    }
    clients::gluon_fusion(sm,output);
}

void clients::gluon_fusion(const model&,const std::filesystem::path& output) {
    linked::file(output/"gluon_fusion.hpp")<<header;
    linked::file(output/"run.cpp")<<driver;
    linked::file(output/"CMakeLists.txt")<<pair_build::build<<R"cmake(if(NOT HEPCAT_BUILD)
    message(FATAL_ERROR "Set HEPCAT_BUILD to a HEPCAT build with HEPCAT_SM_PAIR=ON")
endif()
set(pair_loop_definition GLUON_FUSION)
)cmake"<<pair_build::link_nlo;
}
} // namespace hepcat::sm_loop
