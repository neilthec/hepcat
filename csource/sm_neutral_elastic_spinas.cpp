#include "sm_neutral_elastic.hpp"
#include "sm_linked_spinas.hpp"
#include "sm_loop_clients.hpp"
#include "sm_pair_spinas_build.hpp"

namespace hepcat::sm_loop {
void write_neutral_elastic_spinas(const model& sm,const std::filesystem::path& output) {
    const auto dir=output/"formulas";
    std::filesystem::create_directories(dir);
    for (const std::string key:{"ZZZZ","ZZhh","ZhZh"}) {
        const auto axes=neutral_elastic_axes(key);
        for (char a:axes[0]) for(char b:axes[1]) for(char c:axes[2]) for(char d:axes[3]) {
            const std::string spin{a,b,c,d};
            const auto f=sew_neutral_elastic(sm,key,spin);
            linked::formula(dir,key+"."+spin+".born",f.born);
            linked::formula(dir,key+"."+spin+".loop",f.loop);
        }
    }
    clients::neutral_elastic(sm,output);
}

void clients::neutral_elastic(const model&,const std::filesystem::path& output) {
    linked::file(output/"neutral_elastic.hpp")<<R"cpp(#pragma once
#include "sm_neutral_elastic_point.hpp"
#include <spinas.h>
#include <cmath>
#include <stdexcept>

namespace neutral_elastic_project {
using namespace hepcat::sm_loop;
#define HC_PREPARED_NEUTRAL_ELASTIC 1
struct channel : hepcat::sm_loop::neutral_elastic_kernel {
    channel(const hepcat::model& sm,const std::string& key)
        :neutral_elastic_kernel(sm,key,hepcat::sm_loop::model_ew_inputs(sm)) {}
};
struct process {
    process(const channel& prepared,ldouble e,ldouble z):point(prepared.evaluate(e,z)) {}
    neutral_elastic_point point;
    process(const hepcat::model& sm,const std::string& key,ldouble e,ldouble z)
        :point(evaluate_neutral_elastic(sm,key,e,z,model_ew_inputs(sm))) {}
    neutral_spin amp(const std::array<int,4>& spin) const {
        const ldouble n=std::sqrt(.5L);
        for (int j=0;j<4;++j)
            if (spin[j]!=0 && ((spin[j]!=2 && spin[j]!=-2) || point.born.axes[j]=="h"))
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
    linked::file(output/"run.cpp")<<R"cpp(#include "neutral_elastic.hpp"
#include <iostream>
#include <iomanip>
int main(int argc,char** argv) {
    if (argc!=2 && argc!=5) throw std::invalid_argument("Supply models [ZZZZ|ZZhh|ZhZh energy_GeV cosine]");
    const hepcat::model sm(argv[1],1,"SM",4);
    const std::string key=argc==2?"ZZhh":argv[2];
    const auto e=argc==2?300.L:std::stold(argv[3]),z=argc==2?.3L:std::stold(argv[4]);
    const neutral_elastic_project::process p(sm,key,e,z);
    const auto result=p.average();
    std::cout<<std::setprecision(15)<<key.substr(0,2)<<" -> "<<key.substr(2)<<" at "<<e<<" GeV, cos(theta) "<<z
             <<"\nSpin averaged Born square = "<<result.born
             <<"\nSpin averaged 2 Re(B* V) = "<<result.interference.real()<<'\n';
}
)cpp";
    linked::file(output/"CMakeLists.txt")<<pair_build::build<<R"cmake(if(NOT HEPCAT_BUILD)
    message(FATAL_ERROR "Set HEPCAT_BUILD to a HEPCAT build with HEPCAT_SM_PAIR=ON")
endif()
set(pair_loop_definition NEUTRAL_ELASTIC)
)cmake"<<pair_build::link_nlo;
}
} // namespace hepcat::sm_loop
