#include "sm_neutral_boson_point.hpp"
#include "sm_gluon_cut.hpp"
#include "sm_tensor_event.hpp"
#ifdef CHECK_SPINAS_NEUTRAL_BOSON
#include "neutral_boson.hpp"
#endif
#include <fstream>
#include <iostream>
#include <algorithm>
#include <set>
#include <sstream>
#include <stdexcept>

namespace {
using namespace hepcat::sm_loop;
using R=long double;
using C=std::complex<R>;
void check(bool ok,const std::string& msg) {if (!ok) throw std::runtime_error(msg);}
using sample=std::tuple<std::string,R,R>;
struct data {
    std::map<std::string,C> signed_terms;
    struct circular {C ref,mg;R square;};
    std::map<std::array<int,4>,circular> helicities;
    R average=-1;
};
std::map<sample,data> read(const std::filesystem::path& dir,R scale) {
    std::map<sample,data> records;
    for (std::string name:{"reference","circular","coefficients","helicity","averaged"}) {
        auto path=dir/(name=="reference" || name=="circular"?"neutral-boson-reference":"neutral-boson-madloop")/
                  (name+".csv");
        std::ifstream file(path);
        std::string line;
        check(bool(std::getline(file,line)),path.string());
        std::set<std::string> keys;
        while (std::getline(file,line)) {
            std::replace(line.begin(),line.end(),',',' ');
            std::istringstream row(line);
            std::string pair;
            R e,z,mu;
            row>>pair>>e>>z>>mu;
            check(row && std::abs(mu-scale)<1e-10L,"Mismatched scale");
            auto& item=records[{pair,e,z}];
            std::string tag=pair+std::to_string(e);
            if (name=="averaged") row>>item.average;
            else if (name=="reference") {
                std::string s(4,' ');
                for (auto& axis:s) row>>axis;
                tag+=s;
                R r,i;
                row>>r>>i;
                check(bool(row),"Truncated linear amplitude");
                item.signed_terms[s]=C(r,i);
            } else {
                std::array<int,4> spin{};
                for (int& h:spin) {row>>h;tag+=std::to_string(h);}
                auto& h=item.helicities[spin];
                if (name=="helicity") row>>h.square;
                else {
                    R r,i;
                    row>>r>>i;
                    check(bool(row),"Truncated circular comparison");
                    if (name=="circular") h.ref=C(r,i);
                    else {
                        h.mg=C(r,i)*(std::count(pair.begin(),pair.end(),'h')%2?-1.L:1.L);
                        R u,v,g,b,value;
                        row>>u>>v>>g>>b>>value;
                        check(row && std::abs(C(u,v))+std::abs(C(g,b))<1.e-13L &&
                              std::abs(value-std::norm(h.mg))<1.e-13L,"MadLoop pole or norm");
                    }
                }
            }
            check(row && keys.insert(tag).second,"Malformed or duplicate check "+tag);
        }
        check(keys.size()==(name=="averaged"?36:630),"Incomplete "+name);
    }
    return records;
}
}

int main(int argc,char** argv) {
    check(argc==3,"Supply model and checks directories");
    const hepcat::model sm(argv[1],1,"SM",4);
    auto in=model_ew_inputs(sm);
    const R a=model_alpha_s(sm);
    const auto all=read(argv[2],in.mz);
    check(all.size()==36,"Mismatched neutral points");
    R linear=0,circular=0,mad=0,square=0,average=0,zero=0,ward=0,poles=0;
    unsigned n=0,nw=0;
#ifdef CHECK_SPINAS_NEUTRAL_BOSON
    std::string previous;
    std::unique_ptr<neutral_boson_project::channel> prepared;
#endif
    for (const auto& [key,ref]:all) {
        const auto& pair=std::get<0>(key);
        const R e=std::get<1>(key),z=std::get<2>(key);
        const auto axes=neutral_axes(pair);
        const unsigned beams=axes[0].size()*axes[1].size();
        const unsigned slots=beams*axes[2].size()*axes[3].size();
        check(ref.average>=0 && ref.signed_terms.size()==slots && ref.helicities.size()==slots,
              "Incomplete "+pair);
#ifdef CHECK_SPINAS_NEUTRAL_BOSON
        if (previous!=pair) {
            prepared.reset();
            prepared=std::make_unique<neutral_boson_project::channel>(sm,pair);
            previous=pair;
        }
        const neutral_boson_project::process sp(*prepared,e,z);
        const auto& pt=sp.point;
#else
        neutral_point pt;
        pt.axes=axes;
        moment_detail::tensor_event event(sm,in,e*e,z,a);
#endif
        const R norm=std::sqrt(ref.average);
        auto residual=[&](R err,R scale,R& peak,const std::string& msg) {
            check(std::isfinite(err),"Nonfinite "+msg);
            if (pair=="AAAh" || pair=="Ahhh") {
                zero=std::max(zero,err);
                check(err<1e-12L,"Charge reversal "+msg);
            } else {
                peak=std::max(peak,err/scale);
                if (!(err<3e-8L*scale)) {
                    std::cerr<<pair<<" at "<<e<<" GeV, "<<msg<<" discrepancy "<<err/scale<<'\n';
                    throw std::runtime_error("Neutral scattering mismatch");
                }
            }
        };
        for (const auto& [k,w]:ref.signed_terms) {
#ifndef CHECK_SPINAS_NEUTRAL_BOSON
            const auto f=sew_neutral_bosons(sm,pair,k);
            const auto p=event.evaluate(f.amplitude);
            poles=std::max(poles,std::abs(p.uv)+std::abs(p.ir));
            pt.linear[k]=p.finite;
            // Compare two independent orders of evaluating the same
            // symbolic projection, including the dimensional remainder.
            if (e==300 && ((pair=="AAAA" && k=="xxtt") || (pair=="AAZh" && k=="xyLh"))) {
                auto expanded=sew_neutral_bosons(sm,pair,k,true);
                auto b=event.evaluate(expanded.amplitude);
                check(std::abs(b.finite-p.finite)+std::abs(b.uv-p.uv)<1.e-11L,
                      "Explicit tensor reduction");
            }
#endif
            residual(std::abs(pt.linear.at(k)-w),norm,linear,k+" signed");
        }
#ifndef CHECK_SPINAS_NEUTRAL_BOSON
        for (unsigned leg=0;leg<4;++leg) if (pair[leg]=='A') {
            std::string test;
            for (const auto& ax:axes) test+=ax.back();
            test[leg]='q';
            const auto p=event.evaluate(sew_neutral_bosons(sm,pair,test).amplitude);
            ward=std::max(ward,std::abs(p.finite)+std::abs(p.uv)+std::abs(p.ir));
            ++nw;
        }
#endif
        R sum=0;
        for (const auto& [h,w]:ref.helicities) {
            auto v=pt.helicity(h);
#ifdef CHECK_SPINAS_NEUTRAL_BOSON
            v=sp.amp(h);
#endif
            residual(std::abs(v-w.ref),norm,circular,"circular");
            residual(std::abs(v-w.mg),norm,mad,"complex MadLoop");
            residual(std::abs(std::norm(v)-w.square),ref.average,square,"MadLoop square");
            sum+=std::norm(v)/beams;
            ++n;
        }
        residual(std::abs(sum-ref.average),ref.average,average,"MadLoop average");
        residual(std::abs(pt.averaged()-ref.average),ref.average,average,"linear average");
        std::cout<<pair<<" "<<e<<" GeV  average "<<sum<<std::endl;
    }
#ifndef CHECK_SPINAS_NEUTRAL_BOSON
    unsigned photons=0;
    for (auto& k:neutral_channels()) photons+=std::count(k.begin(),k.end(),'A');
    check(nw==3*photons,"Missing photon Ward tests");
#endif
    check(n==630 && ward<1e-10L && poles<1e-10L,"Ward, pole or count failure");
    std::cout<<n<<" linear and circular checks "<<linear<<" "<<circular
             <<", MadLoop complex "<<mad<<", squares "<<square<<", 36 averages "<<average
             <<", null "<<zero<<", "<<nw<<" Ward tests "<<ward<<", poles "<<poles<<'\n';
}
