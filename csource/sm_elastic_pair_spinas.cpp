#include "sm_loop_clients.hpp"
#include "sm_elastic_pair.hpp"
#include "sm_linked_spinas.hpp"
#include "sm_pair_spinas_build.hpp"
#include "model.hpp"

namespace hepcat::sm_loop {
namespace {
constexpr auto client=R"cpp(#pragma once
#include "sm_elastic_pair.hpp"
#include "model.hpp"
#include <spinas.h>
#include <cmath>
#include <optional>
#include <stdexcept>

namespace elastic_pair_project {
// Fixed helicities are in the center-of-mass frame, with the outgoing
// charged particle in the positive-x half of the scattering plane.
class process final : public spinas::process {
    hepcat::sm_loop::elastic_pair kernel_;
    std::optional<hepcat::sm_loop::elastic_pair_result> point_;
public:
    process(const hepcat::model& sm,const std::string& field,
            hepcat::sm_loop::ew_inputs in)
        :kernel_(sm,field,in) {}
    process(const hepcat::model& sm,const std::string& field)
        :process(sm,field,hepcat::sm_loop::model_ew_inputs(sm)) {}
    ldouble mass() const {return kernel_.mass();}
    void set_kinematics(ldouble s,ldouble z) {
        point_.reset();
        point_=kernel_.evaluate(s,z);
    }
    void set_momenta(const ldouble a[],const ldouble b[],const ldouble q[],const ldouble r[]) override {
        point_.reset();
        for (auto p:{a,b,q,r}) if (!(p[0]>0))
            throw std::invalid_argument("Require future directed momenta");
        for (unsigned i=0;i<4;++i) if (!(std::abs((a[i]+b[i])-(q[i]+r[i]))<=1.e-10L*(a[0]+b[0])))
            throw std::invalid_argument("Momentum mismatch");
        const auto m=mass();
        const spinas::particle p1(a,m),p2(b,m),p3(q,m),p4(r,m);
        const auto s=2*(p1.dot(p2)+m*m);
        if (!(s>4*m*m)) throw std::invalid_argument("Closed elastic threshold");
        const auto z=2*(p1.dot(p4)-p1.dot(p3))/(s-4*m*m);
        set_kinematics(s,z);
    }
    const auto& result() const {
        if (!point_) throw std::logic_error("Set a physical event first");
        return *point_;
    }
    auto amp(std::array<int,4> h) const {return result().helicity(h);}
    ldouble amp2() const {return result().born;}
};
} // namespace elastic_pair_project
)cpp";
constexpr auto example=R"cpp(#include "elastic_pair.hpp"
#include <iomanip>
#include <iostream>

int main(int argc,char** argv) try {
    if (argc!=2 && argc!=5)
        throw std::invalid_argument("Usage: pair-run models [field energy_GeV cosine]");
    const hepcat::model sm(argv[1],1,"SM",4);
    const std::string i=argc==2?"e":argv[2];
    const ldouble E=argc==2?500:std::stold(argv[3]),z=argc==2?.4L:std::stold(argv[4]);
    if (!(E>0)) throw std::invalid_argument("Require positive energy");
    elastic_pair_project::process pair(sm,i);
    pair.set_kinematics(E*E,z);
    const auto v=pair.result().virt;
    const auto h=pair.amp({-1,1,-1,1});
    std::cout<<std::setprecision(16)<<"Elastic "<<i<<" "<<sm.antiparticle(i)<<" at "<<E<<" GeV, cos(theta) "<<z<<'\n'
             <<"Born square                 "<<pair.amp2()<<'\n'
             <<"Virtual EW correction, 2 B*V\n"
             <<"  Single infrared pole      "<<v.ir<<'\n'
             <<"  Finite part               "<<v.finite<<'\n'
             <<"Fixed -+-+ finite amplitude "<<h.loop.finite<<'\n'
             <<"A cross section also requires real photon emission.\n";
} catch (const std::exception& e) {std::cerr<<e.what()<<'\n';return 1;}
)cpp";
} // namespace

void write_elastic_pair_spinas(const model& sm,const std::filesystem::path& output) {
    const auto dir=output/"formulas";
    std::filesystem::create_directories(dir);
    auto index=linked::file(output/"helicities.tsv");
    index<<"field\th1\th2\th3\th4\tfile_prefix\n";
    for (const auto& f:sm.particles()) {
        if (f.spin2!=1 || f.mass=="0" || f.color!=1) continue;
        for (int i:{-1,1}) for (int j:{-1,1}) for (int k:{-1,1}) for (int l:{-1,1}) {
            const std::array<int,4> h{i,j,k,l};
            std::string key=f.name+".";
            for (int sign:h) key+=sign>0?'p':'m';
            const auto x=sew_elastic_pair(sm,f.name,h);
            linked::formula(dir,key+".born",x.born);
            linked::formula(dir,key+".loop",x.loop);
            index<<f.name;
            for (int sign:h) index<<'\t'<<sign;
            index<<'\t'<<key<<'\n';
        }
    }
    clients::elastic_pair(sm,output);
}

void clients::elastic_pair(const model&,const std::filesystem::path& output) {
    linked::file(output/"elastic_pair.hpp")<<client;
    linked::file(output/"run.cpp")<<example;
    linked::file(output/"CMakeLists.txt")<<pair_build::build<<R"cmake(if(NOT HEPCAT_BUILD)
    message(FATAL_ERROR "Set HEPCAT_BUILD to a HEPCAT build with HEPCAT_SM_PAIR=ON")
endif()
set(pair_loop_definition PAIR_ELASTIC)
)cmake"<<pair_build::link_nlo;
}
} // namespace hepcat::sm_loop
