#include "sm_neutral_pair.hpp"
#include "sm_pair_weak_inputs.hpp"
#include "sm_pair_spinas_build.hpp"
#include "sm_linked_spinas.hpp"
#include <set>

namespace hepcat::sm_loop {
namespace {
constexpr auto client=R"cpp(#pragma once
#include "sm_neutral_pair.hpp"
#include "model.hpp"
#include <spinas.h>
#include <optional>
#include <stdexcept>

namespace neutral_pair_project {
// The helicities refer to the pair center-of-mass frame. Use the
// scattering plane phase for both the Born and loop amplitudes.
class process final : public spinas::process {
    hepcat::sm_loop::neutral_pair kernel_;
    std::optional<hepcat::sm_loop::neutral_pair_result> point_;
public:
    process(const hepcat::model& sm,const std::string& beam,const std::string& field,
            hepcat::sm_loop::ew_inputs in)
        :kernel_(sm,beam,field,in) {}
    process(const hepcat::model& sm,const std::string& beam,const std::string& field)
        :process(sm,beam,field,hepcat::sm_loop::model_ew_inputs(sm)) {}
    ldouble beam_mass() const {return 0;}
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
            throw std::invalid_argument("Pair momentum mismatch");
        const auto m=mass(),n=beam_mass();
        const spinas::particle p1(a,n),p2(b,n),p3(q,m),p4(r,m);
        const auto s=2*(p1.dot(p2)+n*n);
        if (!(s>4*m*m && s>4*n*n))
            throw std::invalid_argument("Closed pair or threshold");
        const auto z=2*(p1.dot(p4)-p1.dot(p3))/std::sqrt((s-4*n*n)*(s-4*m*m));
        set_kinematics(s,z);
    }
    const hepcat::sm_loop::neutral_pair_result& result() const {
        if (!point_) throw std::logic_error("Set a physical event first");
        return *point_;
    }
    auto amp(std::array<int,4> h) const {return result().helicity(h);}
    ldouble amp2() const {return result().born;}
};
} // namespace neutral_pair_project
)cpp";

constexpr auto example=R"cpp(#include "neutral_pair.hpp"
#include <iomanip>
#include <iostream>

int main(int argc,char** argv) try {
    if (argc!=2 && argc!=6)
        throw std::invalid_argument("Usage: pair-run models [beam field energy_GeV cosine]");
    const hepcat::model sm(argv[1],1,"SM",4);
    const std::string beam=argc==2?"ne":argv[2],q=argc==2?"t":argv[3];
    const ldouble E=argc==2?500:std::stold(argv[4]),z=argc==2?.4L:std::stold(argv[5]);
    if (!(E>0)) throw std::invalid_argument("Require positive energy");
    neutral_pair_project::process pair(sm,beam,q);
    pair.set_kinematics(E*E,z);
    const auto v=pair.result().virt;
    const auto spin=pair.amp({-1,1,-1,1});
    std::cout<<std::setprecision(16)<<beam<<" "<<sm.antiparticle(beam)<<" -> "
             <<q<<" "<<sm.antiparticle(q)<<" at "<<E<<" GeV, cos(theta) "<<z<<'\n'
             <<"Born square               "<<pair.amp2()<<'\n'
             <<"Virtual EW correction, 2 B*V\n"
             <<"  Single infrared pole    "<<v.ir<<'\n'
             <<"  Finite part              "<<v.finite<<'\n'
             <<"Single color, helicities -+-+, finite amplitude "<<spin.loop.finite<<'\n'
             <<"Charged final states require real photon emission for a cross section.\n";
} catch (const std::exception& e) {std::cerr<<e.what()<<'\n';return 1;}
)cpp";
} // namespace

void write_neutral_pair_spinas(const model& sm,const std::filesystem::path& output) {
    const auto dir=output/"formulas";
    std::filesystem::create_directories(dir);
    auto index=linked::file(output/"helicities.tsv");
    index<<"beam\tfield\th1\th2\th3\th4\tfile_prefix\n";
    std::set<std::string> previous;
    for (const auto& f:sm.particles()) {
        if (f.spin2!=1 || f.color!=1 || f.mass!="0") continue;
        previous.insert(f.name);
        for (const auto& q:sm.particles()) {
            // Visit a pair of neutral flavors just once. A charged
            // exchange on the beam excludes that final flavor here.
            if (q.spin2!=1 || previous.count(q.name) || pair_detail::has_exchange_pairing(sm,f,q)) continue;
            for (unsigned i=0;i<4;++i) {
                if (q.mass=="0" && i!=1) continue;
                const std::array<int,4> h{-1,1,i&2?1:-1,i&1?1:-1};
                std::string key=f.name+"."+q.name+".";
                for (auto sign:h) key+=sign>0?'p':'m';
                const auto x=sew_neutral_pair(sm,f.name,q.name,h);
                linked::formula(dir,key+".born",x.born);
                linked::formula(dir,key+".loop",x.loop);
                index<<f.name<<'\t'<<q.name;
                for (auto sign:h) index<<'\t'<<sign;
                index<<'\t'<<key<<'\n';
            }
        }
    }
    linked::file(output/"neutral_pair.hpp")<<client;
    linked::file(output/"run.cpp")<<example;
    linked::file(output/"CMakeLists.txt")<<pair_build::build<<R"cmake(if(NOT HEPCAT_BUILD)
    message(FATAL_ERROR "Set HEPCAT_BUILD to a HEPCAT build with HEPCAT_SM_PAIR=ON")
endif()
set(pair_loop_definition PAIR_NEUTRAL)
)cmake"<<pair_build::link_nlo;
}
} // namespace hepcat::sm_loop
