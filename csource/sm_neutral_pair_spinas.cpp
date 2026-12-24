#include "sm_loop_clients.hpp"
#include "sm_neutral_pair.hpp"
#include "sm_pair_exchange.hpp"
#include "sm_pair_weak_inputs.hpp"
#include "sm_pair_spinas_build.hpp"
#include "sm_linked_spinas.hpp"
#include <set>

namespace hepcat::sm_loop {
namespace {
constexpr auto client=R"cpp(
// The helicities refer to the pair center-of-mass frame. Use the
// scattering plane phase for both the Born and loop amplitudes.
class process final : public spinas::process {
    kernel_type kernel_;
    std::optional<result_type> point_;
public:
    process(const hepcat::model& sm,const std::string& beam,const std::string& field,
            hepcat::sm_loop::ew_inputs in)
        :kernel_(sm,beam,field,in) {}
    process(const hepcat::model& sm,const std::string& beam,const std::string& field)
        :process(sm,beam,field,hepcat::sm_loop::model_ew_inputs(sm)) {}
    ldouble beam_mass() const {return kernel_.beam_mass();}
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
    const result_type& result() const {
        if (!point_) throw std::logic_error("Set a physical event first");
        return *point_;
    }
    auto amp(std::array<int,4> h) const {return result().helicity(h);}
    ldouble amp2() const {return result().born;}
};
} // namespace
)cpp";

constexpr auto example=R"cpp(#include <iomanip>
#include <iostream>

int main(int argc,char** argv) try {
    if (argc!=2 && argc!=6)
        throw std::invalid_argument("Usage: pair-run models [beam field energy_GeV cosine]");
    const hepcat::model sm(argv[1],1,"SM",4);
    const std::string beam=argc==2?"ne":argv[2],q=argc==2?default_field:argv[3];
    const ldouble E=argc==2?500:std::stold(argv[4]),z=argc==2?.4L:std::stold(argv[5]);
    if (!(E>0)) throw std::invalid_argument("Require positive energy");
    pair_client::process pair(sm,beam,q);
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
             <<"Charged states require real photon emission for a cross section.\n";
} catch (const std::exception& e) {std::cerr<<e.what()<<'\n';return 1;}
)cpp";
void scattering(const model& sm,const std::filesystem::path& output,bool repeated) {
    const auto dir=output/"scattering";
    std::filesystem::create_directories(dir);
    for (const auto& f:sm.particles()) {
        if (f.spin2!=1 || f.color!=1 || f.mass!="0") continue;
        for (const auto& g:sm.particles()) {
            if (g.spin2!=1 || g.color!=1 || g.mass!="0" || (f.name==g.name)!=repeated ||
                f.name>g.name) continue;
            for (bool like:{false,true}) {
                if (repeated && !like) continue;
                const auto x=sew_neutrino_scattering(sm,f.name,g.name,like);
                const auto key=f.name+"."+g.name+(like?".like":".unlike");
                linked::formula(dir,key+".born",x.born);
                linked::formula(dir,key+".loop",x.loop);
            }
        }
    }
}
void project(const std::filesystem::path& output,bool exchange) {
    const std::string name=exchange?"exchange_pair":"neutral_pair";
    const auto header=exchange?"sm_pair_exchange.hpp":"sm_neutral_pair.hpp";
    linked::file(output/(name+".hpp"))
        <<"#pragma once\n#include \""<<header<<"\"\n#include \"sm_pair_exchange.hpp\"\n"
        <<"#include \"model.hpp\"\n#include <spinas.h>\n#include <optional>\n#include <stdexcept>\n"
        <<"namespace "<<name<<"_project {\n"
        <<"using elastic=hepcat::sm_loop::neutrino_scattering;\n"
        <<"using kernel_type=hepcat::sm_loop::"<<name<<";\n"
        <<"using result_type=hepcat::sm_loop::"<<name<<"_result;\n"
        <<client;
    linked::file(output/"run.cpp")<<"#include \""<<name<<".hpp\"\n"
        <<"namespace pair_client="<<name<<"_project;\n"
        <<"constexpr auto default_field=\""<<(exchange?"ne":"t")<<"\";\n"<<example;
    linked::file(output/"CMakeLists.txt")<<pair_build::build<<R"cmake(if(NOT HEPCAT_BUILD)
    message(FATAL_ERROR "Set HEPCAT_BUILD to a HEPCAT build with HEPCAT_SM_PAIR=ON")
endif()
set(pair_loop_definition PAIR_NEUTRAL)
)cmake"<<pair_build::link_nlo;
}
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
    clients::neutral_pair(sm,output);
}

void clients::quark_leptons(const model&,const std::filesystem::path& output) {
    linked::file(output/"quark_leptons.hpp")<<R"cpp(#pragma once
#include "sm_quark_leptons.hpp"
#include <spinas.h>

namespace quark_leptons_project {
class process final : public spinas::process {
    hepcat::sm_loop::quark_leptons kernel_;
    std::optional<hepcat::sm_loop::neutral_transfer_result> point_;
public:
    process(const hepcat::model& sm,const std::string& beam,const std::string& field,
            hepcat::sm_loop::ew_inputs in) : kernel_(sm,beam,field,in) {}
    process(const hepcat::model& sm,const std::string& beam,const std::string& field)
        :process(sm,beam,field,hepcat::sm_loop::model_ew_inputs(sm)) {}
    void set_kinematics(ldouble s,ldouble z) {
        point_.reset();
        point_=kernel_.evaluate(s,z);
    }
    void set_momenta(const ldouble a[],const ldouble b[],const ldouble q[],const ldouble r[]) override {
        point_.reset();
        for (auto v:{a,b,q,r}) if (!(v[0]>0)) throw std::invalid_argument("Nonpositive energy");
        for (unsigned i=0;i<4;++i)
            if (!(std::abs(a[i]+b[i]-q[i]-r[i])<=1.e-10L*(a[0]+b[0])))
                throw std::invalid_argument("Momentum mismatch");
        const auto m=kernel_.beam_mass(),n=kernel_.mass();
        const spinas::particle p1(a,m),p2(b,m),p3(q,n);
        const auto s=2*(m*m+p1.dot(p2));
        if (!(s>4*m*m && s>4*n*n)) throw std::invalid_argument("Pair threshold");
        set_kinematics(s,(s-4*p1.dot(p3))/std::sqrt((s-4*m*m)*(s-4*n*n)));
    }
    const auto& result() const {
        if (!point_) throw std::logic_error("Set the kinematics first");
        return *point_;
    }
    auto amp(std::array<int,4> h) const {
        unsigned index=0;
        for (int x:h) {
            if (x!=1 && x!=-1) throw std::invalid_argument("Invalid helicity");
            index=2*index+(x>0);
        }
        return result().amplitudes.at(index);
    }
    ldouble amp2() const {return result().born;}
};
}
)cpp";
    linked::file(output/"run.cpp")<<R"cpp(#include "quark_leptons.hpp"
#include <iomanip>
#include <iostream>
int main(int argc,char** argv) try {
    if (argc!=6) throw std::invalid_argument("Usage: pair-run models quark lepton energy_GeV cosine");
    const hepcat::model sm(argv[1],1,"SM",4);
    const ldouble e=std::stold(argv[4]);
    if (!(e>0)) throw std::invalid_argument("Expected positive energy");
    quark_leptons_project::process p(sm,argv[2],argv[3]);
    p.set_kinematics(e*e,std::stold(argv[5]));
    const auto& v=p.result();
    std::cout<<std::setprecision(16)<<argv[2]<<" "<<sm.antiparticle(argv[2])<<" -> "
             <<argv[3]<<" "<<sm.antiparticle(argv[3])<<"\n"
             <<"Born square              "<<p.amp2()<<"\n"
             <<"Electroweak interference "<<v.ew.finite<<"    single IR pole "<<v.ew.ir<<"\n"
             <<"Strong interference      "<<v.strong.finite<<"    single IR pole "<<v.strong.ir<<"\n";
} catch (const std::exception& e) {std::cerr<<e.what()<<'\n';return 1;}
)cpp";
    linked::file(output/"CMakeLists.txt")<<pair_build::build<<R"cmake(if(NOT HEPCAT_BUILD)
    message(FATAL_ERROR "Set HEPCAT_BUILD to the matching one-loop build")
endif()
set(pair_loop_definition PAIR_NEUTRAL)
)cmake"<<pair_build::link_nlo;
}

void clients::neutral_transfer(const model&,const std::filesystem::path& output) {
    linked::file(output/"neutral_transfer.hpp")<<R"cpp(#pragma once
#include "model.hpp"
#include "sm_neutral_pair.hpp"
#include "sm_symbolic_inputs.hpp"
#include <spinas.h>
#include <optional>
#include <stdexcept>

namespace neutral_transfer_project {
class process final : public spinas::process {
    hepcat::sm_loop::neutral_transfer kernel_;
    std::optional<hepcat::sm_loop::neutral_transfer_result> point_;
    ldouble beam_mass_,mass_;
    int helicity_;
public:
    process(const hepcat::model& sm,const std::string& beam,const std::string& field,
            hepcat::sm_loop::ew_inputs in)
        :kernel_(sm,beam,field,in),
         beam_mass_(sm.particle(beam).mass=="0"?0:
                    hepcat::sm_loop::symbolic::bindings(sm,in).at(sm.particle(beam).mass)),
         mass_(hepcat::sm_loop::symbolic::bindings(sm,in).at(sm.particle(field).mass)),
         helicity_(sm.particle(beam).name==beam?-1:1) {}
    process(const hepcat::model& sm,const std::string& beam,const std::string& field)
        :process(sm,beam,field,hepcat::sm_loop::model_ew_inputs(sm)) {}
    void set_kinematics(ldouble s,ldouble z) {
        point_.reset();
        point_=kernel_.evaluate(s,z);
    }
    void set_momenta(const ldouble a[],const ldouble b[],const ldouble q[],const ldouble r[]) override {
        point_.reset();
        for (auto v:{a,b,q,r}) if (!(v[0]>0)) throw std::invalid_argument("Nonpositive energy");
        for (unsigned i=0;i<4;++i)
            if (!(std::abs(a[i]+b[i]-q[i]-r[i])<=1.e-10L*(a[0]+b[0])))
                throw std::invalid_argument("Momentum mismatch");
        const spinas::particle p1(a,beam_mass_),p2(b,mass_),p3(q,beam_mass_),p4(r,mass_);
        const auto n2=beam_mass_*beam_mass_,m2=mass_*mass_;
        const auto k=2*p1.dot(p2),s=k+m2+n2,lambda=k*k-4*n2*m2;
        if (!(k>0 && lambda>0)) throw std::invalid_argument("Scattering at threshold");
        set_kinematics(s,1-4*s*(p1.dot(p3)-n2)/lambda);
    }
    const auto& result() const {
        if (!point_) throw std::logic_error("Set the kinematics first");
        return *point_;
    }
    hepcat::sm_loop::neutral_transfer_result::spin amp(std::array<int,4> h) const {
        for (int x:h) if (x!=1 && x!=-1) throw std::invalid_argument("Invalid helicity");
        if (beam_mass_>0)
            return result().amplitudes[8*(h[0]>0)+4*(h[1]>0)+2*(h[2]>0)+(h[3]>0)];
        if (h[0]!=helicity_ || h[2]!=helicity_) return {};
        return result().amplitudes[2*(h[1]>0)+(h[3]>0)];
    }
    ldouble amp2() const {return result().born;}
};
}
)cpp";
    linked::file(output/"run.cpp")<<R"cpp(#include "neutral_transfer.hpp"
#include <iomanip>
#include <iostream>

int main(int argc,char** argv) try {
    if (argc!=6) throw std::invalid_argument("Usage: pair-run models lepton partner energy_GeV cosine");
    const hepcat::model sm(argv[1],1,"SM",4);
    const ldouble e=std::stold(argv[4]);
    if (!(e>0)) throw std::invalid_argument("Expected positive energy");
    neutral_transfer_project::process p(sm,argv[2],argv[3]);
    p.set_kinematics(e*e,std::stold(argv[5]));
    const auto& v=p.result();
    std::cout<<std::setprecision(16)<<argv[2]<<" "<<argv[3]<<" -> "<<argv[2]<<" "<<argv[3]<<"\n"
             <<"Born square              "<<p.amp2()<<"\n"
             <<"Electroweak interference "<<v.ew.finite<<"    single IR pole "<<v.ew.ir<<"\n"
             <<"Strong interference      "<<v.strong.finite<<"    single IR pole "<<v.strong.ir<<"\n"
             <<"Use run_hosts.py to include radiation and integrate the cross section.\n";
} catch (const std::exception& e) {std::cerr<<e.what()<<'\n';return 1;}
)cpp";
    linked::file(output/"CMakeLists.txt")<<pair_build::build<<R"cmake(if(NOT HEPCAT_BUILD)
    message(FATAL_ERROR "Set HEPCAT_BUILD to the matching one-loop build")
endif()
set(pair_loop_definition PAIR_NEUTRAL)
)cmake"<<pair_build::link_nlo;
}

void clients::neutral_pair(const model& sm,const std::filesystem::path& output) {
    scattering(sm,output,false);
    project(output,false);
}

void write_exchange_pair_spinas(const model& sm,const std::filesystem::path& output) {
    const auto dir=output/"formulas";
    std::filesystem::create_directories(dir);
    auto index=linked::file(output/"helicities.tsv");
    index<<"beam\tfield\th1\th2\th3\th4\tfile_prefix\n";
    for (const auto& f:sm.particles()) {
        if (f.spin2!=1 || f.color!=1) continue;
        const bool inverse=f.mass!="0";
        for (const auto& g:sm.particles()) {
            if (g.spin2!=1 || g.color!=1) continue;
            if (inverse?g.mass!="0":!pair_detail::has_exchange_pairing(sm,f,g)) continue;
            for (unsigned i=0;i<4;++i) {
                if (!inverse && g.mass=="0" && i!=1) continue;
                const auto h=inverse?std::array<int,4>{i&2?1:-1,i&1?1:-1,-1,1}:
                                     std::array<int,4>{-1,1,i&2?1:-1,i&1?1:-1};
                std::string key=f.name+"."+g.name+".";
                for (auto sign:h) key+=sign>0?'p':'m';
                const auto x=sew_exchange_pair(sm,f.name,g.name,h);
                linked::formula(dir,key+".born",x.born);
                linked::formula(dir,key+".loop",x.loop);
                index<<f.name<<'\t'<<g.name;
                for (auto sign:h) index<<'\t'<<sign;
                index<<'\t'<<key<<'\n';
            }
        }
    }
    clients::exchange_pair(sm,output);
}

void clients::exchange_pair(const model& sm,const std::filesystem::path& output) {
    scattering(sm,output,true);
    project(output,true);
}
} // namespace hepcat::sm_loop
