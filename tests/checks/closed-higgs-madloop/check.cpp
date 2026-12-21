// Signed coefficients from continued MadLoop numerators. This is an
// analytic pole check, never a phase-space sample or a partial width.
#include "model.hpp"
#include "sm_closed_pair.hpp"
#include "sm_gluon_cut.hpp"
#include "sm_higgs_formula.hpp"
#include "sm_scalar_vectors.hpp"
#include "sm_three_zero.hpp"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <tuple>

namespace {
using namespace hepcat::sm_loop;
using R = long double;
using C = ct_value::number;
using std::string;
using key = std::tuple<string,string,int,string>;
using table = std::map<key,ct_value>;

void require(bool ok, const string& what) {
    if (!ok) throw std::runtime_error(what);
}

table calculate(const hepcat::model& sm) {
    table values;
    const auto in=model_ew_inputs(sm);
    const auto alpha=model_alpha_s(sm);
    const higgs_formula scalar(sm,3);
    for (const auto& f:{cubic_legs{"Z","Z","Z"},cubic_legs{"Z","h","h"}}) {
        const auto x=project_cubic(sm,f);
        require(x.products && x.zero && x.zero->plain_text()=="0","Missing structural zero");
    }
    for (int scale:{1,2}) {
        auto input=in;
        input.scale*=scale;
        auto add=[&](string name,string state,const ct_value& q={}) {
            require(values.emplace(key{name,"ew",scale,state},q).second,"Duplicate projection");
        };
        add("hhh","ss",scalar.evaluate(input,{}).total);
        for (const string name:{"hzz","hww"}) {
            const string field=name=="hzz"?"Z":"W+";
            const auto L=evaluate_scalar_vectors(sew_scalar_vectors(sm,field,true),sm,input);
            const auto T=evaluate_scalar_vectors(sew_scalar_vectors(sm,field,false),sm,input);
            for (char a:string("Lxy")) for (char b:string("Lxy"))
                add(name,string{a,b},a==b?(a=='L'?L:T).total:ct_value{});
        }
        for (char z:string("zxy")) {
            add("zhh",string{z}+"ss");
            for (char a:string("Lxy")) for (char b:string("Lxy")) {
                const string axes{z,a,b};
                add("zzz",axes);
                add("zww",axes,evaluate_vector_triplet(sew_vector_triplet(sm,axes),sm,input).total);
            }
        }
        for (const string name:{"htt","ztt"}) {
            const auto vertex=sew_closed_pair(sm,name=="htt"?"h":"Z","t");
            const auto data=evaluate_closed_pair(vertex,sm,input,alpha);
            for (const auto& entry:data.helicities) {
                const string spin{entry.first>0?'+':'-',entry.second>0?'+':'-'};
                add(name,spin,entry.ew);
                auto qcd=entry.qcd;
                qcd.tree=entry.ew.tree;
                values.emplace(key{name,"qcd",scale,spin},qcd);
            }
        }
    }
    require(values.size()==184,"Incomplete prediction");
    return values;
}

void compare(const hepcat::model& sm,const string& path) {
    std::ifstream input(path);
    string line;
    require(std::getline(input,line) && line.find("process,sector,mu,spin,born_re,born_im,")==0,
            "Missing continued MadLoop table");
    auto data=calculate(sm);
    const R mz=model_ew_inputs(sm).mz;
    R worst=0,tree=0,uv=0,ir=0,finite=0,identities=0;
    unsigned active_rational=0,active_phase=0;
    while (std::getline(input,line)) {
        std::replace(line.begin(),line.end(),',',' ');
        std::istringstream row(line);
        string name,group,spin;
        R mu;
        require(bool(row>>name>>group>>mu>>spin),"Missing projection");
        const int scale=mu<1.5L*mz?1:2;
        require(std::abs(mu-scale*mz)<2.e-12L,"Wrong scale");
        const auto it=data.find({name,group,scale,spin});
        const string where=name+" "+group+" "+spin;
        require(it!=data.end(),"Unknown or duplicate projection "+where);
        auto pair=[&]() {
            R a,b;
            require(bool(row>>a>>b) && std::isfinite(a) && std::isfinite(b),"Bad entry "+where);
            return C(a,b);
        };
        const C B=pair(),R2=pair(),U=pair(),I=pair(),V=pair();
        const C dU=pair(),dI=pair(),dV=pair(),phase=pair();
        const C totalU=pair(),totalI=pair(),totalV=pair();
        require((row>>std::ws).eof(),"Additional fields "+where);
        active_rational+=std::abs(R2)>1.e-12L;
        active_phase+=std::abs(phase)>1.e-12L;
        auto check=[&](C value,C expected,R& largest) {
            const auto err=std::abs(value-expected);
            require(err<2.e-11L,"Signed amplitude mismatch at "+where);
            largest=std::max(largest,err);
            worst=std::max(worst,err);
        };
        // Proper and local terms depend on the continuation. Check
        // their sum before comparing the physical spin projection.
        check(U+dU,totalU,identities);
        check(I+dI,totalI,identities);
        check(V+dV+phase,totalV,identities);
        const auto& x=it->second;
        check(x.tree,B,tree);
        check(x.uv,totalU,uv);
        check(x.ir,totalI,ir);
        check(x.finite,totalV,finite);
        data.erase(it);
    }
    require(data.empty() && input.eof(),"Missing MadLoop projections");
    require(active_rational && active_phase,"Missing rational or absorptive controls");
    std::cout<<"184 continued MadLoop projections. Absolute maxima, GeV\n"
             <<"Born "<<tree<<"   UV "<<uv<<"   IR "<<ir<<"   finite "<<finite
             <<"   assembly "<<identities<<"   all "<<worst<<"\n"
             <<active_rational<<" nonzero R2 rows and "<<active_phase<<" absorptive conversions\n";
}
}

int main(int argc,char** argv) try {
    require(argc==3,"Supply model directory and projections.csv");
    compare(hepcat::model(argv[1],1,"SM",4),argv[2]);
} catch (const std::exception& e) {std::cerr<<e.what()<<'\n';return 1;}
