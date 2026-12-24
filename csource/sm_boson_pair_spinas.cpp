#include "sm_loop_clients.hpp"
#include "sm_boson_pair.hpp"
#include "sm_gluon_quark_internal.hpp"
#include "sm_neutrino_boson_links.hpp"
#include "sm_boson_pair_internal.hpp"
#include "sm_linked_spinas.hpp"
#include "sm_pair_spinas_build.hpp"

namespace hepcat::sm_loop {
namespace {
constexpr auto client=R"cpp(#pragma once
#include "sm_boson_pair.hpp"
#include "sm_gluon_quark_internal.hpp"
#include "model.hpp"
#include "sm_boson_pair_internal.hpp"
#include "sm_symbolic_inputs.hpp"
#include <spinas.h>
#include <cmath>
#include <optional>
#include <stdexcept>

namespace boson_pair_project {
using namespace hepcat::sm_loop;
template<class Kernel,class Result,auto Order>
class common : public spinas::process {
    Kernel kernel_;
    std::optional<Result> point_;
protected:
    ldouble scale_,m1_,m2_,m3_,m4_,colors_;
    bool transfer_=false;
    unsigned beam_states_=0;
public:
    common(const hepcat::model& sm,const std::string& pair,const std::string& field,ew_inputs in)
        :kernel_(sm,pair,field,in),scale_(in.scale),colors_(sm.particle(field).color) {
        hepcat::Algebra algebra(&sm.algebra());
        hepcat::validation::parameters params;
        for (const auto& [k,v]:symbolic::bindings(sm,in)) params[k]=v;
        const auto mode=Order(sm,pair,field);
        auto mass=[&](const std::string& label) {
            return hepcat::validation::evaluate_scalar(
                algebra,algebra.parse(sm.particle(label).mass),params).real();
        };
        m1_=mass(mode.first);
        transfer_=mode.transfer;
        m2_=mass(transfer_?mode.incident():mode.second);
        m3_=mass(transfer_?mode.second:mode.final3());
        m4_=mass(transfer_?mode.scattered():mode.final4());
        if (transfer_)
            beam_states_=boson_pair_detail::polarizations(mode.first).size()*(m2_==0?1:2);
    }
    common(const hepcat::model& sm,const std::string& pair,const std::string& field)
        :common(sm,pair,field,model_ew_inputs(sm)) {}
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
        const ldouble mass[]{m1_,m2_,m3_,m4_};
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
        const auto p1=spinas::particle(a,m1_),p2=spinas::particle(b,m2_),p3=spinas::particle(q,m3_);
        const auto s=m1_*m1_+m2_*m2_+2*p1.dot(p2);
        auto chord=[&](ldouble x,ldouble y) {
            if (!(s>(x+y)*(x+y))) throw std::invalid_argument("Closed pair threshold");
            return std::sqrt((s-(x+y)*(x+y))*(s-(x-y)*(x-y)));
        };
        const auto z=((s+m1_*m1_-m2_*m2_)*(s+m3_*m3_-m4_*m4_)-4*s*p1.dot(p3))
                    /(chord(m1_,m2_)*chord(m3_,m4_));
        set_kinematics(s,z);
    }
    const auto& result() const {
        if (!point_) throw std::logic_error("Set a physical event first");
        return *point_;
    }
    auto amp(int h1,int h2,int h3,int h4) const {
        if (transfer_) return result().helicity(h1,h3,h2,h4);
        return result().helicity(h1,h2,h3,h4);
    }
};
class process final : public common<boson_pair,boson_pair_result,boson_pair_detail::order> {
public:
    using common::common;
    ldouble amp2() const {
        ldouble r=0;
        for (const auto& w:result().linear) r+=std::norm(w.second.ew.tree);
        if (transfer_) return r/beam_states_;
        return 4*colors_*r/result().linear.size();
    }
    ct_value interference(bool strong=false) const {
        ct_value r{};
        for (const auto& w:result().linear) {
            auto x=strong?w.second.qcd:w.second.ew;
            const auto b=x.tree;
            x.tree=0;
            r=r+(2.L*std::conj(b))*x;
        }
        if (transfer_) return (1.L/beam_states_)*r;
        return (4*colors_/result().linear.size())*r;
    }
};
} // namespace boson_pair_project

namespace gluon_quark_project {
using namespace hepcat::sm_loop;
class process final : public boson_pair_project::common<gluon_quark,gluon_quark_result,gluon_quark_detail::order> {
public:
    using common::common;
    ldouble amp2() const {return result().sum().tree.real();}
    moment_detail::tensor_laurent interference(bool strong=false) const {
        const auto sum=result().sum();
        return strong?sum.qcd:sum.ew;
    }
};
} // namespace gluon_quark_project
)cpp";
constexpr auto example=R"cpp(#include "boson_pair.hpp"
#include "selection.hpp"
#include <iomanip>
#include <iostream>
int main(int argc,char** argv) try {
    if (argc!=2 && argc!=4)
        throw std::invalid_argument("Usage: pair-run models [energy_GeV cosine]");
    const hepcat::model sm(argv[1],1,"SM",4);
    const ldouble E=argc==2?500:std::stold(argv[2]),z=argc==2?-.4L:std::stold(argv[3]);
    if (!(E>0)) throw std::invalid_argument("Expected positive energy");
    using namespace selected;
    process p(sm,incident,field);
    p.set_kinematics(E*E,z);
    std::cout<<std::setprecision(16)<<incident<<" to a pair starting with "<<field<<"\n"
             <<"Energy (GeV) "<<E<<", cos(theta) "<<z<<'\n'
             <<"Leading spin average "<<p.amp2()<<"\n2 B*V "<<p.interference().finite<<"\nQCD "<<p.interference(true).finite<<'\n';
} catch (const std::exception& e) {std::cerr<<e.what()<<'\n';return 1;}
)cpp";
void write_pair(const model& sm,const std::string& pair,const std::string& field,
                const std::filesystem::path& output,bool octet) {
    const auto mode=octet?gluon_quark_detail::order(sm,pair,field):boson_pair_detail::order(sm,pair,field);
    const auto dir=output/"formulas";
    std::filesystem::create_directories(dir);
    auto index=linked::file(output/"linear.tsv");
    index<<"process\tfield\tp1\tp2\th3\th4\tphase\tLoopInputFirstX\tLoopInputFirstY\tLoopInputFirstL"
         <<"\tLoopInputSecondX\tLoopInputSecondY\tLoopInputSecondL\tLoopInputFermion\tLoopInputAntifermion\n";
    for (char x:boson_pair_detail::polarizations(mode.first))
        for (char y:boson_pair_detail::polarizations(mode.second))
          for (int h:{-1,1}) for (int j:{-1,1}) {
            const std::string phase=x=='y'?(y=='y'?"-1":"I"):(y=='y'?"I":"1");
            index<<pair<<'\t'<<field<<'\t'<<x<<'\t'<<y<<'\t'<<h<<'\t'<<j<<'\t'<<phase;
            for (char p:{x,y}) for (char t:{'x','y','L'}) index<<'\t'<<int(p==t);
            index<<'\t'<<int(h==1)<<'\t'<<int(j==1)<<'\n';
          }
    auto key=pair+"."+field+".";
    std::string label;
    for (char c:key) label+=c=='+'?"Plus":c=='-'?"Minus":std::string(1,c);
    const auto write=[&](const std::string& prefix,const boson_pair_expression& r) {
        linked::formula(dir,prefix+"tree",r.tree);
        linked::formula(dir,prefix+"ew",r.ew);
        linked::formula(dir,prefix+"qcd",r.qcd);
    };
    if (octet) {
        const auto all=gluon_quark_detail::all_spins(sm,pair,field);
        for (unsigned j=0;j<all.size();++j) write(label+std::to_string(j+1)+".",all[j]);
    } else write(label,boson_pair_detail::all_spins(sm,pair,field));
    clients::boson_pair(output,pair,field,octet);
}
} // namespace

void clients::boson_pair(const std::filesystem::path& output,
                         const std::string& pair,const std::string& field,bool octet) {
    linked::file(output/"selection.hpp")<<"#pragma once\nnamespace selected {\n"
        <<"using process="<<(octet?"gluon_quark_project":"boson_pair_project")<<"::process;\n"
        <<"inline constexpr auto incident=\""<<pair<<"\", field=\""<<field<<"\";\n}\n";
    linked::file(output/"boson_pair.hpp")<<client;
    if (!octet && pair.find('_')!=pair.npos)
        linked::file(output/"boson_transfer.hpp")<<"#pragma once\n#include \"boson_pair.hpp\"\n";
    if (octet) linked::file(output/"gluon_quark.hpp")<<"#pragma once\n#include \"boson_pair.hpp\"\n";
    linked::file(output/"run.cpp")<<example;
    linked::file(output/"CMakeLists.txt")<<pair_build::build<<R"cmake(if(NOT HEPCAT_BUILD)
    message(FATAL_ERROR "Set HEPCAT_BUILD to a HEPCAT build with HEPCAT_SM_PAIR=ON")
endif()
set(pair_loop_definition PAIR_BOSON_PAIR)
)cmake"<<pair_build::link_nlo;
}
void export_boson_pair_spinas(const model& sm,const std::string& pair,const std::string& field,
                              const std::filesystem::path& output) {
    write_pair(sm,pair,field,output,false);
}
void export_gluon_quark_spinas(const model& sm,const std::string& pair,const std::string& field,
                               const std::filesystem::path& output) {
    write_pair(sm,pair,field,output,true);
}
} // namespace hepcat::sm_loop
