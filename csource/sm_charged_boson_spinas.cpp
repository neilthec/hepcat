#include "sm_charged_boson.hpp"
#include "sm_linked_spinas.hpp"
#include "sm_loop_clients.hpp"
#include "sm_pair_spinas_build.hpp"

namespace hepcat::sm_loop {
void write_charged_boson_spinas(const model& sm,const std::filesystem::path& output) {
    const auto dir=output/"formulas";
    std::filesystem::create_directories(dir);
    for (const auto& key:charged_boson_channels()) {
        std::string label;
        for (char c:key) label+=c=='+'?'p':c=='-'?'m':c;
        const auto axes=charged_boson_axes(key);
        for (char a:axes[0]) for(char b:axes[1]) for(char c:axes[2]) for(char d:axes[3]) {
            const std::string spin{a,b,c,d};
            const auto f=sew_charged_bosons(sm,key,spin);
            linked::formula(dir,label+"."+spin+".born",f.born);
            linked::formula(dir,label+"."+spin+".loop",f.loop);
        }
    }
    clients::charged_boson(sm,output);
}

void clients::charged_boson(const model&,const std::filesystem::path& output) {
    linked::file(output/"charged_boson.hpp")<<R"cpp(#pragma once
#include "sm_charged_boson_point.hpp"
#include <spinas.h>
#include <cmath>
#include <stdexcept>

#define HC_HAS_CHARGED_BOSON_KERNEL 1
namespace charged_boson_project {
using namespace hepcat::sm_loop;
struct process {
    charged_boson_point point;
    process(const hepcat::model& sm,const std::string& key,ldouble e,ldouble z)
        :point(evaluate_charged_boson(sm,key,e,z,model_ew_inputs(sm))) {}
    process(const charged_boson_kernel& kernel,ldouble e,ldouble z,unsigned workers=1)
        :point(kernel.evaluate(e,z,workers)) {}
    neutral_spin amp(const std::array<int,4>& spin) const {
        const ldouble n=std::sqrt(.5L);
        for (int j=0;j<4;++j)
            if (spin[j]==0 ? point.born.axes[j].size()==2 :
                ((spin[j]!=2 && spin[j]!=-2) || point.born.axes[j]=="h"))
                throw std::invalid_argument("Invalid spin");
        neutral_spin out{};
        for (auto& [s,b]:point.born.linear) {
            cdouble w=1.L;
            for (unsigned j=0;j<4;++j) {
                if ((s[j]=='L'||s[j]=='h')!=(spin[j]==0)) {w=0;break;}
                if (!spin[j]) continue;
                const cdouble y(0,(j==0 || j==3)?-n:n);
                const spinas::cmatrix rotate(n,y,-n,y);
                w*=rotate.get(spin[j]>0,s[j]=='y');
            }
            const std::complex<long double> weight(w.real(),w.imag());
            out.born+=weight*b;
            out.loop+=weight*point.loop.linear.at(s);
            out.ir+=weight*point.soft.linear.at(s);
        }
        return out;
    }
    neutral_interference average() const {return point.average();}
};
}
)cpp";
    linked::file(output/"run.cpp")<<R"cpp(#include "charged_boson.hpp"
#include <iostream>
#include <iomanip>
int main(int argc,char** argv) {
    if (argc!=2 && argc!=5) throw std::invalid_argument("Supply models [incoming_and_outgoing_fields energy_GeV cosine]");
    const hepcat::model sm(argv[1],1,"SM",4);
    const std::string key=argc==2?"AAW+W-":argv[2];
    const auto e=argc==2?300.L:std::stold(argv[3]),z=argc==2?.3L:std::stold(argv[4]);
    const charged_boson_project::process p(sm,key,e,z);
    const auto result=p.average();
    std::size_t split=0;
    for (int i=0;i<2;++i) split+=key.at(split)=='W'?2:1;
    std::cout<<std::setprecision(15)<<key.substr(0,split)<<" -> "<<key.substr(split)<<" at "<<e<<" GeV, cos(theta) "<<z
             <<"\nSpin averaged Born square = "<<result.born
             <<"\nSpin averaged 2 Re(B* V) = "<<result.interference.real()
             <<"\nSpin averaged soft coefficient = "<<result.ir.real()<<'\n';
}
)cpp";
    linked::file(output/"CMakeLists.txt")<<pair_build::build<<R"cmake(if(NOT HEPCAT_BUILD)
    message(FATAL_ERROR "Set HEPCAT_BUILD to a HEPCAT build with HEPCAT_SM_PAIR=ON")
endif()
set(pair_loop_definition CHARGED_BOSON)
)cmake"<<pair_build::link_nlo;
}
} // namespace hepcat::sm_loop
