#include "sm_loop_clients.hpp"
#include "sm_leptonic_current.hpp"
#include "sm_linked_spinas.hpp"
#include "sm_pair_spinas_build.hpp"
#include "model.hpp"

namespace hepcat::sm_loop {
namespace {
constexpr auto client=R"cpp(#pragma once
#include "sm_leptonic_current.hpp"
#include "model.hpp"
#include <spinas.h>
#include <cmath>
#include <optional>
#include <stdexcept>

namespace leptonic_current_project {
// Fixed helicities are in the center-of-mass frame, with the outgoing
// neutrino in the positive-x half of the scattering plane.
class process final : public spinas::process {
    hepcat::sm_loop::leptonic_current kernel_;
    std::optional<hepcat::sm_loop::leptonic_current_result> point_;
public:
    process(const hepcat::model& sm,const std::string& initial,const std::string& final,
            hepcat::sm_loop::ew_inputs in)
        :kernel_(sm,initial,final,in) {}
    process(const hepcat::model& sm,const std::string& initial,const std::string& final)
        :process(sm,initial,final,hepcat::sm_loop::model_ew_inputs(sm)) {}
    ldouble initial_mass() const {return kernel_.initial_mass();}
    ldouble final_mass() const {return kernel_.final_mass();}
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
        const auto n=initial_mass(),m=final_mass();
        const spinas::particle p1(a,0),p2(b,n),p3(q,0),p4(r,m);
        const auto s=2*p1.dot(p2)+n*n;
        if (!(s>n*n && s>m*m)) throw std::invalid_argument("Closed current or threshold");
        const auto z=1-4*s*p1.dot(p3)/((s-n*n)*(s-m*m));
        set_kinematics(s,z);
    }
    const auto& result() const {
        if (!point_) throw std::logic_error("Set a physical event first");
        return *point_;
    }
    auto amp(std::array<int,4> h) const {return result().helicity(h);}
    ldouble amp2() const {return result().born;}
};
} // namespace leptonic_current_project
)cpp";
constexpr auto example=R"cpp(#include "leptonic_current.hpp"
#include <iomanip>
#include <iostream>

int main(int argc,char** argv) try {
    if (argc!=2 && argc!=6)
        throw std::invalid_argument("Usage: pair-run models [initial final energy_GeV cosine]");
    const hepcat::model sm(argv[1],1,"SM",4);
    const std::string i=argc==2?"e":argv[2],j=argc==2?"m":argv[3];
    const ldouble E=argc==2?500:std::stold(argv[4]),z=argc==2?.4L:std::stold(argv[5]);
    if (!(E>0)) throw std::invalid_argument("Require positive energy");
    leptonic_current_project::process pair(sm,i,j);
    pair.set_kinematics(E*E,z);
    const auto v=pair.result().virt;
    const bool negative=i==sm.particle(i).antiname;
    const int s=negative?1:-1;
    const auto h=pair.amp({s,-s,s,-s});
    std::cout<<std::setprecision(16)
             <<(negative?"Antineutrino and lepton, ":"Neutrino and antilepton, ")<<i<<" -> "<<j
             <<" doublet at "<<E<<" GeV, cos(theta) "<<z<<'\n'
             <<"Born square                 "<<pair.amp2()<<'\n'
             <<"Virtual EW correction, 2 B*V\n"
             <<"  Single infrared pole      "<<v.ir<<'\n'
             <<"  Finite part               "<<v.finite<<'\n'
             <<"Fixed "<<(negative?"+-+-":"-+-+")<<" finite amplitude "<<h.loop.finite<<'\n'
             <<"A cross section also requires real photon emission.\n";
} catch (const std::exception& e) {std::cerr<<e.what()<<'\n';return 1;}
)cpp";
} // namespace

void write_leptonic_current_spinas(const model& sm,const std::filesystem::path& output) {
    const auto dir=output/"formulas";
    std::filesystem::create_directories(dir);
    auto index=linked::file(output/"helicities.tsv");
    index<<"beam\tfield\th1\th2\th3\th4\tfile_prefix\n";
    auto charged=[](const auto& p){return p.spin2==1 && p.color==1 && p.mass!="0";};
    for (const auto& f:sm.particles()) if (charged(f))
        for (const auto& g:sm.particles()) if (charged(g) && f.name!=g.name)
            for (int s:{-1,1}) for (int i:{-1,1}) for (int j:{-1,1}) {
                const std::array<int,4> h{s,i,s,j};
                const auto& a=s<0?f.name:f.antiname;
                const auto& b=s<0?g.name:g.antiname;
                std::string key=a+"."+b+".";
                for (int sign:h) key+=sign>0?'p':'m';
                const auto x=sew_leptonic_current(sm,a,b,h);
                linked::formula(dir,key+".born",x.born);
                linked::formula(dir,key+".loop",x.loop);
                index<<a<<'\t'<<b;
                for (int sign:h) index<<'\t'<<sign;
                index<<'\t'<<key<<'\n';
            }
    clients::leptonic_current(sm,output);
}

void clients::leptonic_current(const model&,const std::filesystem::path& output) {
    linked::file(output/"leptonic_current.hpp")<<client;
    linked::file(output/"run.cpp")<<example;
    linked::file(output/"CMakeLists.txt")<<pair_build::build<<R"cmake(if(NOT HEPCAT_BUILD)
    message(FATAL_ERROR "Set HEPCAT_BUILD to a HEPCAT build with HEPCAT_SM_PAIR=ON")
endif()
set(pair_loop_definition PAIR_LEPTONIC_CURRENT)
)cmake"<<pair_build::link_nlo;
}
} // namespace hepcat::sm_loop
