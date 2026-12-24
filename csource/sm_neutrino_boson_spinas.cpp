#include "sm_loop_clients.hpp"
#include "sm_neutrino_boson.hpp"
#include "sm_neutrino_boson_links.hpp"
#include "sm_linked_spinas.hpp"
#include "sm_pair_spinas_build.hpp"

namespace hepcat::sm_loop {
namespace {
constexpr auto client=R"cpp(#pragma once
#include "sm_neutrino_boson.hpp"
#include "model.hpp"
#include <spinas.h>
#include <cmath>
#include <optional>
#include <stdexcept>

namespace neutrino_boson_project {
using namespace hepcat::sm_loop;
class process final : public spinas::process {
    neutrino_boson kernel_;
    std::optional<neutrino_boson_result> point_;
    ldouble scale_,m1_,m2_;
    bool induced_;
public:
    process(const hepcat::model& sm,const std::string& pair,const std::string& field,ew_inputs in)
        :kernel_(sm,pair,field,in),scale_(in.scale),induced_(pair!="ZZ" && pair!="Zh") {
        auto mass=[&](char x){return x=='h'?in.mh:x=='Z'?in.mz:0.L;};
        m1_=mass(pair[0]);
        m2_=mass(pair[1]);
    }
    process(const hepcat::model& sm,const std::string& pair,const std::string& field)
        :process(sm,pair,field,model_ew_inputs(sm)) {}
    void set_scale(ldouble mu) {
        point_.reset();
        if (!(mu>0 && std::isfinite(mu))) throw std::invalid_argument("Expected a positive scale");
        scale_=mu;
    }
    void set_kinematics(ldouble s,ldouble z) {
        point_.reset();
        point_=kernel_.evaluate(s,z,scale_);
    }
    void set_momenta(const ldouble a[],const ldouble b[],const ldouble q[],const ldouble r[]) override {
        point_.reset();
        const ldouble mass[]{m1_,m2_,0,0};
        unsigned j=0;
        for (auto p:{a,b,q,r}) {
            const auto m=mass[j++];
            if (!(p[0]>0 && std::abs(p[0]*p[0]-p[1]*p[1]-p[2]*p[2]-p[3]*p[3]-m*m)
                          <=1.e-10L*p[0]*p[0]))
                throw std::invalid_argument("Require positive-energy momenta on shell");
        }
        for (unsigned i=0;i<4;++i)
            if (!(std::abs((a[i]+b[i])-(q[i]+r[i]))<=1.e-10L*(a[0]+b[0])))
                throw std::invalid_argument("Momenta do not add up");
        const auto p1=spinas::particle(a,m1_),p2=spinas::particle(b,m2_),p3=spinas::particle(q,0);
        const auto s=m1_*m1_+m2_*m2_+2*p1.dot(p2);
        const auto chord=std::sqrt((s-(m1_+m2_)*(m1_+m2_))*(s-(m1_-m2_)*(m1_-m2_)));
        set_kinematics(s,(s+m1_*m1_-m2_*m2_-4*p1.dot(p3))/chord);
    }
    const auto& result() const {
        if (!point_) throw std::logic_error("Set a physical event first");
        return *point_;
    }
    ct_value amp(int h1,int h2,int h3=-1,int h4=1) const {
        return result().helicity(h1,h2,h3,h4);
    }
    // Leading square, averaged over both incident spins. For a
    // loop-induced process this is the modulus squared of V.
    ldouble amp2() const {
        ldouble r=0;
        for (const auto& w:result().linear) r+=std::norm(induced_?w.second.finite:w.second.tree);
        return r/result().linear.size();
    }
    ct_value interference() const {
        ct_value r{};
        for (const auto& w:result().linear) {
            auto x=w.second;
            const auto b=x.tree;
            x.tree=0;
            r=r+(2.L*std::conj(b))*x;
        }
        return r/ldouble(result().linear.size());
    }
};
// Directly evaluate B nu -> B' nu with a single active beam helicity.
// z is the cosine between the incoming and outgoing bosons.
class transfer {
    neutrino_boson kernel_;
    std::size_t incident_spins_;
    bool induced_;
public:
    transfer(const hepcat::model& sm,const std::string& pair,const std::string& field,bool anti)
      :kernel_(sm,pair,field,model_ew_inputs(sm),anti?neutrino_channel::anti_scattering:
                                                 neutrino_channel::scattering),
       incident_spins_(pair.at(0)=='h'?1:pair[0]=='Z'?3:2),
       induced_(pair!="ZZ" && pair!="Zh" && pair!="hZ") {}
    ldouble weight(ldouble s,ldouble z) const {
        const auto point=kernel_.evaluate(s,z);
        long double sum=0;
        for (const auto& [spin,value]:point.linear)
            sum+=induced_?std::norm(value.finite):
                std::norm(value.tree)+2*std::real(std::conj(value.tree)*value.finite);
        return sum/incident_spins_;
    }
};
} // namespace neutrino_boson_project
)cpp";
constexpr auto example=R"cpp(#include "neutrino_boson.hpp"
#include "selection.hpp"
#include <iomanip>
#include <iostream>
int main(int argc,char** argv) try {
    if (argc!=2 && argc!=4)
        throw std::invalid_argument("Usage: pair-run models [energy_GeV cosine]");
    const hepcat::model sm(argv[1],1,"SM",4);
    const ldouble E=argc==2?500:std::stold(argv[2]),z=argc==2?-.4L:std::stold(argv[3]);
    if (!(E>0)) throw std::invalid_argument("Expected positive energy");
    using namespace neutrino_boson_project;
    process p(sm,incident,field);
    p.set_kinematics(E*E,z);
    std::cout<<std::setprecision(16)<<incident<<" to "<<field<<" and its antiparticle\n"
             <<"Energy (GeV) "<<E<<", cos(theta) "<<z<<'\n'
             <<"Leading spin average "<<p.amp2()<<"\n2 B*V "<<p.interference().finite<<'\n';
} catch (const std::exception& e) {std::cerr<<e.what()<<'\n';return 1;}
)cpp";
} // namespace

void export_neutrino_boson_spinas(const model& sm,const std::string& pair,const std::string& field,
                                   const std::filesystem::path& output) {
    neutrino_detail::check(sm,pair,field);
    const auto dir=output/"formulas";
    std::filesystem::create_directories(dir);
    auto index=linked::file(output/"linear.tsv");
    index<<"process\tfield\tp1\tp2\th3\th4\tfile_prefix\n";
    for (char x:neutrino_detail::polarizations(pair[0]))
        for (char y:neutrino_detail::polarizations(pair[1])) {
            const auto key=pair+"."+field+"."+x+y;
            const auto r=sew_neutrino_boson(sm,pair,field,x,y);
            linked::formula(dir,key+".tree",r.tree);
            linked::formula(dir,key+".loop",r.loop);
            index<<pair<<'\t'<<field<<'\t'<<x<<'\t'<<y<<"\t-1\t1\t"<<key<<'\n';
        }
    clients::neutrino_boson(output,pair,field);
}

void clients::neutrino_boson(const std::filesystem::path& output,
                const std::string& pair,const std::string& field) {
    linked::file(output/"selection.hpp")<<"#pragma once\nnamespace neutrino_boson_project {\n"
        <<"inline constexpr auto incident=\""<<pair<<"\", field=\""<<field<<"\";\n}\n";
    linked::file(output/"neutrino_boson.hpp")<<client;
    linked::file(output/"run.cpp")<<example;
    linked::file(output/"CMakeLists.txt")<<pair_build::build<<R"cmake(if(NOT HEPCAT_BUILD)
    message(FATAL_ERROR "Set HEPCAT_BUILD to a HEPCAT build with HEPCAT_SM_PAIR=ON")
endif()
set(pair_loop_definition PAIR_NEUTRINO_BOSON)
)cmake"<<pair_build::link_nlo;
}
} // namespace hepcat::sm_loop
