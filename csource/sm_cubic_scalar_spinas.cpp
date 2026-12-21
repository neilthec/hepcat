#include "sm_cubic_scalar_spinas.hpp"
#include "sm_linked_spinas.hpp"

namespace hepcat::sm_loop {
namespace {
constexpr auto header=R"cpp(#pragma once
#include "cubic_formula.hpp"
#include <spinas.h>
#include <array>
#include <stdexcept>

namespace cubic_project {
using namespace hepcat::sm_loop;
using matrix=spinas::cmatrix;
using complex=ct_value::number;
using point=std::array<matrix,3>;

// One possible set of incoming dyads. No complex conjugation of
// continued momenta is used in the on-shell or conservation tests.
inline point example(long double m) {
    const complex k(0,m*std::sqrt(3.L)/2);
    return {matrix(m,0,0,m),matrix(-m/2+k,0,0,-m/2-k),matrix(-m/2-k,0,0,-m/2+k)};
}

class vertex {
    long double m;
    boson_loops::higgs_result value;
public:
    vertex(const hepcat::model& sm,ew_inputs in):
        m(in.mh),value(higgs_3_loop(sm,in,{})) {}
    explicit vertex(const hepcat::model& sm):vertex(sm,model_ew_inputs(sm)) {}
    const boson_loops::higgs_result& evaluate(const point& p) const {
        for (const auto& a:p) {
            const auto det=a.get(0,0)*a.get(1,1)-a.get(0,1)*a.get(1,0);
            if (!(std::abs(det-m*m)<=1.e-11L*m*m))
                throw std::invalid_argument("Expected three equal on-shell scalar legs");
        }
        const auto sum=p[0]+p[1]+p[2];
        for (int i:{0,1}) for (int j:{0,1})
            if (!(std::abs(sum.get(i,j))<=1.e-11L*m))
                throw std::invalid_argument("Expected all momenta incoming");
        return value;
    }
};
} // namespace cubic_project
)cpp";
constexpr auto driver=R"cpp(#include "cubic.hpp"
#include <iostream>
#include <iomanip>

int main(int argc,char** argv) try {
    if (argc!=2) throw std::invalid_argument("Supply models");
    using namespace cubic_project;
    const hepcat::model sm(argv[1],1,"SM",4);
    const auto input=model_ew_inputs(sm);
    const vertex h(sm,input);
    const auto x=h.evaluate(example(input.mh)).total;
    std::cout<<std::setprecision(16)<<"Three Higgs poles, analytic amplitude in GeV\n"
             <<"Tree  "<<x.tree<<"\nUV    "<<x.uv<<"\nIR    "<<x.ir<<"\nLoop  "<<x.finite<<'\n';
} catch(const std::exception& e) {std::cerr<<e.what()<<'\n'; return 1;}
)cpp";
} // namespace

void write_cubic_scalar_spinas(const model& sm,const std::filesystem::path& dir) {
    const auto out=dir/"formulas";
    std::filesystem::create_directories(out);
    const higgs_formula f(sm,3);
    linked::formula(out,"hhh.tree",f.tree());
    linked::formula(out,"hhh.bare",f.bare());
    linked::formula(out,"hhh.ct",f.counterterm());
    linked::formula(out,"hhh.loop",f.renormalized());
    auto stream=linked::file(dir/"cubic_formula.hpp");
    f.write_cpp(stream);
    linked::project(dir,"cubic",header,driver);
}
} // namespace hepcat::sm_loop
