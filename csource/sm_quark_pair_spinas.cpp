#include "sm_loop_clients.hpp"
#include "sm_quark_pair.hpp"
#include "sm_linked_spinas.hpp"
#include "sm_pair_spinas_build.hpp"
#include "model.hpp"

namespace hepcat::sm_loop {
namespace {
constexpr auto client=R"cpp(#pragma once
#include "sm_quark_pair.hpp"
#include "model.hpp"
#include <spinas.h>
#include <cmath>
#include <optional>
#include <stdexcept>

namespace quark_pair_project {
using namespace hepcat::sm_loop;
class process final : public spinas::process {
    quark_pair kernel_;
    std::optional<quark_pair_result> point_;
    ldouble scale_;
public:
    process(const hepcat::model& sm,const std::string& beam,const std::string& field,
            ew_inputs in,quark_channel channel=quark_channel::neutral)
        :kernel_(sm,beam,field,in,channel),scale_(in.scale) {}
    process(const hepcat::model& sm,const std::string& beam,const std::string& field,
            quark_channel channel=quark_channel::neutral)
        :process(sm,beam,field,model_ew_inputs(sm),channel) {}
    auto masses() const {return kernel_.masses();}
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
        const auto m=masses();
        unsigned j=0;
        for (auto p:{a,b,q,r}) {
            const auto u=m[j]*m[j];
            if (!(p[0]>0 && std::abs(p[0]*p[0]-p[1]*p[1]-p[2]*p[2]-p[3]*p[3]-u)
                             <=1.e-10L*p[0]*p[0]))
                throw std::invalid_argument("Require positive-energy momenta on shell");
            ++j;
        }
        for (unsigned i=0;i<4;++i)
            if (!(std::abs((a[i]+b[i])-(q[i]+r[i]))<=1.e-10L*(a[0]+b[0])))
                throw std::invalid_argument("Momentum mismatch");
        const spinas::particle p1(a,m[0]),p2(b,m[1]),p3(q,m[2]);
        const auto s=2*p1.dot(p2)+m[0]*m[0]+m[1]*m[1];
        auto momentum=[&](ldouble x,ldouble y) {
            if (!(s>(x+y)*(x+y))) throw std::invalid_argument("Closed quark threshold");
            return std::sqrt((s-(x+y)*(x+y))*(s-(x-y)*(x-y))/(4*s));
        };
        const auto x=s+m[0]*m[0]-m[1]*m[1],y=s+m[2]*m[2]-m[3]*m[3];
        const auto z=(x*y/(4*s)-p1.dot(p3))/(momentum(m[0],m[1])*momentum(m[2],m[3]));
        set_kinematics(s,z);
    }
    const auto& result() const {
        if (!point_) throw std::logic_error("Set a physical event first");
        return *point_;
    }
    auto amp(std::array<int,4> h) const {return result().helicity(h);}
    ldouble amp2() const {return result().average.tree();}
};
} // namespace quark_pair_project
)cpp";
constexpr auto example=R"cpp(#include "quark_pair.hpp"
#include "selection.hpp"
#include <iomanip>
#include <iostream>
int main(int argc,char** argv) try {
    if (argc!=2 && argc!=4)
        throw std::invalid_argument("Usage: pair-run models [energy_GeV cosine]");
    const hepcat::model sm(argv[1],1,"SM",4);
    const ldouble E=argc==2?500:std::stold(argv[2]),z=argc==2?.4L:std::stold(argv[3]);
    if (!(E>0)) throw std::invalid_argument("Expected positive energy");
    using namespace quark_pair_project;
    process p(sm,beam,field,channel);
    p.set_kinematics(E*E,z);
    const auto& r=p.result().average;
    std::cout<<std::setprecision(16)<<"Energy (GeV) "<<E<<", cos(theta) "<<z<<'\n'
             <<"Born square "<<p.amp2()<<"\n2 B*V by coupling order\n";
    const char* names[]{"e^6","e^4 gs^2","e^2 gs^4","gs^6"};
    for (unsigned j=0;j<4;++j)
        std::cout<<"  "<<names[j]<<"    IR pole "<<r.virt[j].ir
                 <<"    finite "<<r.virt[j].finite<<'\n';
    std::cout<<"A cross section also requires real emission.\n";
} catch (const std::exception& e) {std::cerr<<e.what()<<'\n';return 1;}
)cpp";
} // namespace

void write_quark_pair_spinas(const model& sm,const std::filesystem::path& output,
                              const std::string& beam,const std::string& field,
                              quark_channel channel) {
    const auto dir=output/"formulas";
    std::filesystem::create_directories(dir);
    auto index=linked::file(output/"helicities.tsv");
    index<<"beam\tfield\tchannel\th1\th2\th3\th4\tfile_prefix\n";
    const std::string mode=channel==quark_channel::weak_transfer?"weak_transfer":
                           channel==quark_channel::transfer?"transfer":
                           channel==quark_channel::neutral?"neutral":"charged";
    for (int i:{-1,1}) for (int j:{-1,1}) for (int k:{-1,1}) for (int l:{-1,1}) {
        const std::array<int,4> h{i,j,k,l};
        std::string key=mode+"."+beam+"."+field+".";
        for (int sign:h) key+=sign>0?'p':'m';
        const auto x=sew_quark_pair(sm,beam,field,h,channel);
        auto save=[&](const std::string& name,const auto& pair) {
            linked::formula(dir,key+"."+name+".1",pair.singlet);
            linked::formula(dir,key+"."+name+".8",pair.octet);
        };
        save("bornEW",x.electroweak);
        save("bornGG",x.strong);
        save("ew",x.ew);
        save("mixed",x.mixed);
        save("qcd",x.qcd);
        index<<beam<<'\t'<<field<<'\t'<<mode;
        for (int sign:h) index<<'\t'<<sign;
        index<<'\t'<<key<<'\n';
    }
    clients::quark_pair(output,beam,field,channel);
}

void clients::quark_pair(const std::filesystem::path& output,
                const std::string& beam,const std::string& field,quark_channel channel) {
    const std::string mode=channel==quark_channel::weak_transfer?"weak_transfer":
                           channel==quark_channel::transfer?"transfer":
                           channel==quark_channel::neutral?"neutral":"charged";
    linked::file(output/"selection.hpp")<<"#pragma once\nnamespace quark_pair_project {\n"
        <<"inline constexpr auto beam=\""<<beam<<"\", field=\""<<field<<"\";\n"
        <<"inline constexpr auto channel=hepcat::sm_loop::quark_channel::"<<mode<<";\n}\n";
    linked::file(output/"quark_pair.hpp")<<client;
    if (channel==quark_channel::weak_transfer)
        linked::file(output/"weak_transfer.hpp")<<"#pragma once\n#include \"quark_pair.hpp\"\n";
    linked::file(output/"run.cpp")<<example;
    linked::file(output/"CMakeLists.txt")<<pair_build::build<<R"cmake(if(NOT HEPCAT_BUILD)
    message(FATAL_ERROR "Set HEPCAT_BUILD to a HEPCAT build with HEPCAT_SM_PAIR=ON")
endif()
set(pair_loop_definition PAIR_QUARK)
)cmake"<<pair_build::link_nlo;
}
} // namespace hepcat::sm_loop
