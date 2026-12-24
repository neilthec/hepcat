#include "sm_loop_clients.hpp"
#include "sm_semileptonic_current.hpp"
#include "sm_linked_spinas.hpp"
#include <set>
#include "sm_pair_spinas_build.hpp"
#include "model.hpp"

namespace hepcat::sm_loop {
namespace {
constexpr auto client=R"cpp(#pragma once
#include "sm_semileptonic_current.hpp"
#include "model.hpp"
#include <spinas.h>
#include <cmath>
#include <optional>
#include <stdexcept>

namespace semileptonic_current_project {
// Fixed helicities are in the center-of-mass frame, with the upper
// member of the outgoing doublet in the positive-x half of the scattering plane.
class process final : public spinas::process {
    hepcat::sm_loop::semileptonic_current kernel_;
    bool inverse_;
    std::optional<hepcat::sm_loop::semileptonic_current_result> point_;
public:
    process(const hepcat::model& sm,const std::string& initial,const std::string& final,
            hepcat::sm_loop::ew_inputs in)
        :kernel_(sm,initial,final,in),inverse_(sm.particle(initial).color==3) {}
    process(const hepcat::model& sm,const std::string& initial,const std::string& final,
            hepcat::sm_loop::ew_inputs in,long double alpha_s)
        :kernel_(sm,initial,final,in,alpha_s),inverse_(sm.particle(initial).color==3) {}
    process(const hepcat::model& sm,const std::string& initial,const std::string& final)
        :process(sm,initial,final,hepcat::sm_loop::model_ew_inputs(sm)) {}
    ldouble lepton_mass() const {return kernel_.lepton_mass();}
    ldouble up_mass() const {return kernel_.up_mass();}
    ldouble down_mass() const {return kernel_.down_mass();}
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
        const auto m=lepton_mass(),u=up_mass(),d=down_mass();
        const spinas::particle p1(inverse_?q:a,0),p2(inverse_?r:b,m),
                               p3(inverse_?a:q,u),p4(inverse_?b:r,d);
        const auto s=2*p1.dot(p2)+m*m;
        if (!(s>m*m && s>(u+d)*(u+d))) throw std::invalid_argument("Closed current or threshold");
        const auto k=std::sqrt((s-(u+d)*(u+d))*(s-(u-d)*(u-d)));
        const auto z=(s+u*u-d*d-4*s*p1.dot(p3)/(s-m*m))/k;
        set_kinematics(s,z);
    }
    const auto& result() const {
        if (!point_) throw std::logic_error("Set a physical event first");
        return *point_;
    }
    auto amp(std::array<int,4> h) const {return result().helicity(h);}
    ldouble amp2() const {return result().born;}
};
} // namespace semileptonic_current_project
)cpp";
constexpr auto example=R"cpp(#include "semileptonic_current.hpp"
#include <iomanip>
#include <iostream>

int main(int argc,char** argv) try {
    if (argc!=2 && argc!=6)
        throw std::invalid_argument("Usage: pair-run models [initial final energy_GeV cosine]");
    const hepcat::model sm(argv[1],1,"SM",4);
    const std::string i=argc==2?"e":argv[2],j=argc==2?"u":argv[3];
    const ldouble E=argc==2?500:std::stold(argv[4]),z=argc==2?.4L:std::stold(argv[5]);
    if (!(E>0)) throw std::invalid_argument("Require positive energy");
    semileptonic_current_project::process pair(sm,i,j);
    pair.set_kinematics(E*E,z);
    const auto& v=pair.result();
    const int t=i==sm.particle(i).name?1:-1;
    const auto h=pair.amp({-t,t,-t,t});
    std::cout<<std::setprecision(16)<<"Semileptonic charged current, "<<i<<" -> "<<j
             <<" doublet at "<<E<<" GeV, cos(theta) "<<z<<'\n'
             <<"Born square                 "<<pair.amp2()<<'\n'
             <<"Virtual EW correction, 2 B*V\n"
             <<"  Single infrared pole      "<<v.ew.ir<<'\n'
             <<"  Finite part               "<<v.ew.finite<<'\n'
             <<"Virtual QCD correction, 2 B*V\n"
             <<"  Single infrared pole      "<<v.qcd.ir<<'\n'
             <<"  Finite part               "<<v.qcd.finite<<'\n'
             <<"Single-color sample, EW     "<<h.ew.finite<<'\n'
             <<"Single-color sample, QCD    "<<h.qcd.finite<<'\n'
             <<"A cross section also requires real photon and gluon emission.\n";
} catch (const std::exception& e) {std::cerr<<e.what()<<'\n';return 1;}
)cpp";
} // namespace

void write_semileptonic_current_spinas(const model& sm,const std::filesystem::path& output) {
    const auto dir=output/"formulas";
    std::filesystem::create_directories(dir);
    auto index=linked::file(output/"helicities.tsv");
    index<<"beam\tfield\th1\th2\th3\th4\tfile_prefix\n";
    std::set<std::string> ups;
    for (const auto& row:sm.vertices()) if (row.legs.size()==3 && row.legs[2]=="W-") {
        const auto& up=sm.particle(row.legs[0]);
        if (up.color==3 && up.spin2==1) ups.insert(up.name);
    }
    for (const auto& f:sm.particles()) {
        if (f.spin2!=1 || f.mass=="0" || f.color!=1) continue;
        for (const auto& field:ups) for (bool cp:{false,true}) for (bool inverse:{false,true}) {
            const auto& lepton=cp?f.antiname:f.name;
            const auto& up=cp?sm.particle(field).antiname:field;
            const auto& beam=inverse?up:lepton;
            const auto& final=inverse?lepton:up;
            for (int i:{-1,1}) for (int j:{-1,1}) for (int k:{-1,1}) {
                const auto h=inverse?std::array<int,4>{j,k,cp?1:-1,i}:std::array<int,4>{cp?1:-1,i,j,k};
                std::string key=beam+"."+final+".";
                for (int sign:h) key+=sign>0?'p':'m';
                const auto x=sew_semileptonic_current(sm,beam,final,h);
                linked::formula(dir,key+".born",x.born);
                linked::formula(dir,key+".ew",x.ew);
                linked::formula(dir,key+".qcd",x.qcd);
                index<<beam<<'\t'<<final;
                for (int sign:h) index<<'\t'<<sign;
                index<<'\t'<<key<<'\n';
            }
        }
    }
    clients::semileptonic_current(sm,output);
}

void clients::semileptonic_current(const model&,const std::filesystem::path& output) {
    linked::file(output/"semileptonic_current.hpp")<<client;
    linked::file(output/"run.cpp")<<example;
    linked::file(output/"CMakeLists.txt")<<pair_build::build<<R"cmake(if(NOT HEPCAT_BUILD)
    message(FATAL_ERROR "Set HEPCAT_BUILD to a HEPCAT build with HEPCAT_SM_PAIR=ON")
endif()
set(pair_loop_definition PAIR_SEMILEPTONIC_CURRENT)
)cmake"<<pair_build::link_nlo;
}
} // namespace hepcat::sm_loop
