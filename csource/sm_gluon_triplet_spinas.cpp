#include "sm_gluon_triplet.hpp"
#include "sm_linked_spinas.hpp"
#include "model.hpp"

namespace hepcat::sm_loop {
namespace {
constexpr auto header=R"cpp(#pragma once
#include "sm_gluon_triplet.hpp"
#include <spinas.h>
#include <cmath>
#include <stdexcept>
#include "sm_color_spin.hpp"

namespace three_gluon_project {
using namespace hepcat::sm_loop;
using spinas::cvector;
inline cdouble bracket(const cvector& a,const cvector& b) {
    return a.get(0)*b.get(1)-a.get(1)*b.get(0);
}
inline long double structure(unsigned a,unsigned b,unsigned c) {
    using color_project::generator;
    cdouble x{};
    for (unsigned i=0;i<3;++i) for (unsigned j=0;j<3;++j) for (unsigned k=0;k<3;++k)
        x+=(generator(i,j,a)*generator(j,k,b)-generator(i,j,b)*generator(j,k,a))*generator(k,i,c);
    return 2*x.imag();
}
class vertex {
    gluon_triplet_result f;
public:
    vertex(const hepcat::model& sm,ew_inputs in,long double alpha)
       :f(evaluate_gluon_triplet(sew_gluon_triplet(sm),sm,in,alpha)) {}
    explicit vertex(const hepcat::model& sm)
       :vertex(sm,model_ew_inputs(sm),model_alpha_s(sm)) {}

    // Use the independent spinors on one complex branch. The other
    // three spinors are all proportional at exactly null kinematics.
    gluon_triplet_amplitude stripped(std::array<int,3> h,bool angle,
                                     const std::array<cvector,3>& x) const {
        return gluon_triplet_project(f,h,angle,
            {bracket(x[0],x[1]),bracket(x[1],x[2]),bracket(x[2],x[0])});
    }
    ct_value amp(std::array<int,3> h,bool angle,const std::array<cvector,3>& x,
                 unsigned a,unsigned b,unsigned c) const {
        return ct_value(structure(a,b,c))*stripped(h,angle,x).total;
    }
};
} // namespace three_gluon_project
)cpp";
constexpr auto driver=R"cpp(#include "three_gluon.hpp"
#include "model.hpp"
#include <iostream>
#include <iomanip>
int main(int argc,char** argv) try {
    if (argc!=2) throw std::invalid_argument("Supply models");
    const hepcat::model sm(argv[1],1,"SM",4);
    const three_gluon_project::vertex v(sm);
    const std::array<spinas::cvector,3> x{spinas::cvector(1,0),spinas::cvector(0,1),spinas::cvector(-1,-1)};
    std::cout<<std::setprecision(12)<<"Three gluons on the square branch, colors 0 1 2\n";
    for (int sign:{1,-1}) {
        const auto a=v.amp({1,1,sign},false,x,0,1,2);
        std::cout<<(sign==1?"+++":"++-")<<"   Born "<<a.tree<<"   UV "<<a.uv
                 <<"   IR "<<a.ir<<"   finite "<<a.finite<<'\n';
    }
} catch(const std::exception& e) {std::cerr<<e.what()<<'\n';return 1;}
)cpp";
} // namespace

void write_gluon_triplet_spinas(const model& sm,const std::filesystem::path& dir) {
    const auto folder=dir/"formulas";
    std::filesystem::create_directories(folder);
    const auto f=sew_gluon_triplet(sm);
    for (int i:{-1,1}) for (int j:{-1,1}) for (int k:{-1,1}) {
        const auto x=gluon_triplet_spinors(f,{i,j,k});
        const std::string id{i>0?'p':'m',j>0?'p':'m',k>0?'p':'m'};
        linked::formula(folder,id+".tree",x.tree);
        linked::formula(folder,id+".proper",x.proper);
        linked::formula(folder,id+".shift",x.shift);
        linked::formula(folder,id+".loop",x.loop);
    }
    linked::project(dir,"three_gluon",header,driver);
}
} // namespace hepcat::sm_loop
