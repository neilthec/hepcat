#include "sm_four_higgs_spinas.hpp"
#include "sm_linked_spinas.hpp"

namespace hepcat::sm_loop {
namespace {
constexpr auto program=R"cpp(#include "four_higgs.hpp"
#include <iostream>
#include <iomanip>

int main(int argc,char** argv) try {
    using namespace hepcat::sm_loop;
    if (argc!=2) throw std::invalid_argument("Supply the model directory");
    const hepcat::model sm(argv[1],1,"SM",4);
    const auto in=model_ew_inputs(sm);
    higgs_spinas p(sm,in);
    std::cout<<std::setprecision(12)<<"hh -> hh, tree and virtual amplitude without the common i\n";
    for (auto [energy,cosine]:{std::pair{300.L,-.3L},std::pair{500.L,.4L},std::pair{800.L,-.27L}}) {
        const auto E=energy/2,k=std::sqrt(E*E-in.mh*in.mh);
        const auto x=k*std::sqrt(1-cosine*cosine),z=k*cosine;
        const long double a[]={E,0,0,k},b[]={E,0,0,-k},c[]={E,x,0,z},d[]={E,-x,0,-z};
        p.set_momenta(a,b,c,d);
        std::cout<<energy<<" GeV   cos = "<<cosine<<"   Born "<<p.amp()<<"   loop "<<p.loop()<<'\n';
    }
} catch (const std::exception& e) {std::cerr<<e.what()<<'\n';return 1;}
)cpp";
} // namespace

void write_four_higgs_spinas(const model& sm,const std::filesystem::path& path) {
    const auto dir=path/"formulas";
    std::filesystem::create_directories(dir);
    const higgs_formula f(sm,4);
    linked::formula(dir,"hhhh.tree",f.tree());
    linked::formula(dir,"hhhh.bare",f.bare());
    linked::formula(dir,"hhhh.ct",f.counterterm());
    linked::formula(dir,"hhhh.loop",f.renormalized());
    auto stream=linked::file(path/"higgs4.hpp");
    f.write_cpp(stream);
    linked::project(path,"four_higgs","#pragma once\n#include \"sm_higgs_spinas.hpp\"\n",program);
    std::ofstream cmake;
    cmake.exceptions(std::ios::badbit|std::ios::failbit);
    cmake.open(path/"CMakeLists.txt",std::ios::app);
    cmake<<R"cmake(find_library(masters NAMES hepcat_qed_nlo HINTS "${HEPCAT_BUILD}" NO_DEFAULT_PATH REQUIRED)
target_link_libraries(four_higgs-core PUBLIC "${masters}")
)cmake";
}
} // namespace hepcat::sm_loop
