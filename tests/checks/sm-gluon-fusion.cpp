#include "sm_gluon_fusion_point.hpp"
#include "sm_gluon_cut.hpp"
#include "sm_tensor_event.hpp"
#ifdef CHECK_SPINAS_GLUON_FUSION
#include "gluon_fusion.hpp"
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
    std::map<std::string,std::array<C,4>> signed_terms;
    struct circular {C ref,mg;R square;};
    std::map<std::array<int,4>,circular> helicities;
    R average=-1;
};
std::map<sample,data> read(const std::filesystem::path& dir,R scale) {
    std::map<sample,data> records;
    for (std::string name:{"reference","circular","coefficients","helicity","averaged"}) {
        auto path=dir/(name=="reference" || name=="circular"?"gluon-boson-reference":"gluon-boson-madloop")/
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
                for (C& c:item.signed_terms[s]) {
                    R r,i;
                    row>>r>>i;
                    check(bool(row),"Truncated linear comparison");
                    c={r,i};
                }
            } else {
                if (name=="coefficients") {
                    int mode;
                    row>>mode;
                    check(mode==4,"Unexpected MadLoop mode");
                }
                std::array<int,4> spin{};
                for (int& h:spin) {row>>h;tag+=std::to_string(h);}
                auto& h=item.helicities[spin];
                if (name=="helicity") row>>h.square;
                else {
                    R r,i;
                    row>>r>>i;
                    check(bool(row),"Truncated circular comparison");
                    if (name=="circular") h.ref=C(r,i);
                    else h.mg=C(r,i)*(pair=="Zh"?-.5L:.5L);
                }
            }
            check(row && keys.insert(tag).second,"Malformed or duplicate check "+tag);
        }
        check(keys.size()==(name=="averaged"?21:408),"Incomplete "+name);
    }
    return records;
}
}

int main(int argc,char** argv) {
    check(argc==3,"Supply model and checks directories");
    const hepcat::model sm(argv[1],1,"SM",4);
    // In gg -> hh the scalar exchange can only have a Higgs pole.
    // In particular, cancel the s from the gluons before emission.
    const auto exchange=sew_gluon_fusion(sm,"hh","xxhh").higgs;
    const auto wl=exchange.mathematica(false);
    check(wl.find("LoopPairC")!=std::string::npos &&
          wl.find("Power[HEPCATNative`Symbols`LoopS, -1]")==std::string::npos,
          "Unexpected scalar projection in gluon fusion");
    auto in=model_ew_inputs(sm);
    const R a=model_alpha_s(sm);
    // Exchange one gluon with a boson. The gluon pair now carries a
    // spacelike invariant. Compare opposite beam directions before
    // averaging over spins and check both charge orientations of W.
    {
        const R e=500.L,z=.337L;
        std::map<std::string,R> sums;
        for (std::string key:{"GAGA","GAGZ","GZGA","GZGZ","GhGh","GZGh","GhGZ",
                              "GW+GW+","GW-GW-","GAGh","GhGA"}) {
#ifdef CHECK_SPINAS_GLUON_FUSION
            const gluon_fusion_project::process sp(sm,key,e,z);
            const auto& pt=sp.point;
            check(sp.amp2()==pt.averaged(),"Scattering SPINAS projection");
#else
            const auto pt=evaluate_gluon_fusion(sm,key,e,z,in,a);
            moment_detail::tensor_event event(sm,in,e*e,z,a);
            for (int j=0;j<4;++j) if (pt.axes[j].size()==2) {
                std::string spin;
                for (const auto& basis:pt.axes) spin+=basis.back();
                spin[j]='q';
                auto v=event.evaluate(sew_gluon_fusion(sm,key,spin).amplitude);
                check(std::abs(v.finite)+std::abs(v.uv)+std::abs(v.ir)<1e-10L,
                      "Scattering Ward contraction "+key);
            }
#endif
            check(pt.divisor==2*pt.axes[1].size(),"Scattering color and spin average");
            const R total=pt.averaged()*pt.divisor;
            check(std::isfinite(total) && (key=="GAGh" || key=="GhGA"?total<1e-23L:total>0),
                  "Charge reversal or nonfinite scattering "+key);
            sums[key]=total;
        }
        for (auto pair:{std::pair{"GZGA","GAGZ"},std::pair{"GZGh","GhGZ"},std::pair{"GW+GW+","GW-GW-"}})
            check(std::abs(sums.at(pair.first)/sums.at(pair.second)-1)<1e-8L,
                  std::string("Crossed spin sum ")+pair.first);
        bool rejected=false;
        try { (void)evaluate_gluon_fusion(sm,"GZGh",in.mh,z,in,a); }
        catch (const std::invalid_argument&) {rejected=true;}
        check(rejected,"Closed scattering threshold");
        rejected=false;
        try { (void)fusion_axes("GW+GW-"); }
        catch (const std::invalid_argument&) {rejected=true;}
        check(rejected,"Changed W charge");
    }
    const auto all=read(argv[2],in.mz);
    check(all.size()==21,"Mismatched fusion points");
    // A photon and a gluon have identical spin couplings up to their
    // couplings and color. In the two-gluon trace their generators
    // commute. Interchanging the two species therefore changes only
    // the incident color average, by a factor of eight. Use three
    // distinct (s,z) points on the same immutable channel.
    {
#ifdef CHECK_SPINAS_GLUON_FUSION
        const gluon_fusion_project::channel prepared(sm,"GAGA");
#else
        const gluon_fusion_kernel prepared(sm,"GAGA",in,a);
#endif
        for (const auto& [key,ref]:all) if (std::get<0>(key)=="AA") {
            const auto e=std::get<1>(key),z=std::get<2>(key);
#ifdef CHECK_SPINAS_GLUON_FUSION
            const auto value=gluon_fusion_project::process(prepared,e,z).amp2();
#else
            const auto value=prepared.evaluate(e,z).averaged();
#endif
            check(std::abs(value/(8*ref.average)-1)<3e-8L,"Prepared gluon-photon transfer");
        }
    }
    R linear=0,circular=0,mad=0,square=0,average=0,zero=0,ward=0,poles=0;
    unsigned n=0,nw=0;
    for (const auto& [key,ref]:all) {
        const auto& pair=std::get<0>(key);
        const R e=std::get<1>(key),z=std::get<2>(key);
        const auto axes=fusion_axes(pair);
        const unsigned slots=4*axes[2].size()*axes[3].size();
        check(ref.average>=0 && ref.signed_terms.size()==slots && ref.helicities.size()==slots,
              "Incomplete "+pair);
#ifdef CHECK_SPINAS_GLUON_FUSION
        const gluon_fusion_project::process sp(sm,pair,e,z);
        const auto& pt=sp.point;
#else
        fusion_point pt{axes,{}};
        moment_detail::tensor_event event(sm,in,e*e,z,a);
#endif
        const R norm=std::sqrt(ref.average);
        auto residual=[&](R err,R scale,R& peak,const std::string& msg) {
            check(std::isfinite(err),"Nonfinite "+msg);
            if (pair=="Ah") {
                zero=std::max(zero,err);
                check(err<1e-12L,"Charge reversal "+msg);
            } else {
                peak=std::max(peak,err/scale);
                if (!(err<3e-8L*scale)) {
                    std::cerr<<pair<<" at "<<e<<" GeV, "<<msg<<" discrepancy "<<err/scale<<'\n';
                    throw std::runtime_error("Fusion mismatch");
                }
            }
        };
        for (const auto& [k,w]:ref.signed_terms) {
#ifndef CHECK_SPINAS_GLUON_FUSION
            const auto f=sew_gluon_fusion(sm,pair,k);
            unsigned i=0;
            for (const auto* part:{&f.box,&f.higgs,&f.axial}) {
                const auto p=event.evaluate(*part);
                poles=std::max(poles,std::abs(p.uv)+std::abs(p.ir));
                residual(std::abs(p.finite-w[i++]),norm,linear,k+" component");
                pt.linear[k]+=p.finite;
            }
#endif
            residual(std::abs(pt.linear.at(k)-w[3]),norm,linear,k+" total");
        }
#ifndef CHECK_SPINAS_GLUON_FUSION
        // Replace every massless external vector in turn. Include
        // chiral products with exactly one longitudinal polarization.
        for (int leg=0;leg<4;++leg) if (axes[leg].size()==2) {
            std::string test="xy";
            for (int j:{2,3}) test+=axes[j].back();
            if (axes[2]=="tyL" && axes[3]=="tyL") test[2]='t';
            test[leg]='q';
            const auto f=sew_gluon_fusion(sm,pair,test);
            auto p=event.evaluate(f.amplitude);
            ward=std::max(ward,std::abs(p.finite)+std::abs(p.uv)+std::abs(p.ir));
            ++nw;
        }
#endif
        R sum=0;
        for (const auto& [h,w]:ref.helicities) {
            auto v=pt.helicity(h);
#ifdef CHECK_SPINAS_GLUON_FUSION
            check(std::abs(sp.amp(h,1,3))==0,"Color delta");
            v=sp.amp(h,2,2);
#endif
            residual(std::abs(v-w.ref),norm,circular,"circular");
            residual(std::abs(v-w.mg),norm,mad,"complex MadLoop");
            residual(std::abs(8*std::norm(v)-w.square),ref.average,square,"MadLoop square");
            sum+=std::norm(v)/32;
            ++n;
        }
        residual(std::abs(sum-ref.average),ref.average,average,"MadLoop average");
        residual(std::abs(pt.averaged()-ref.average),ref.average,average,"linear average");
        std::cout<<pair<<" "<<e<<" GeV  average "<<sum<<std::endl;
    }
    check(n==408 && ward<1e-10L && poles<1e-11L,"Ward, pole or count failure");
    std::cout<<n<<" linear and circular checks "<<linear<<" "<<circular
             <<", MadLoop complex "<<mad<<", squares "<<square<<", 21 averages "<<average
             <<", null "<<zero<<", "<<nw<<" Ward tests "<<ward<<", poles "<<poles<<'\n';
}
