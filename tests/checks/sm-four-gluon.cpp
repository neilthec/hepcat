#include "sm_four_gluon_point.hpp"
#include "sm_gluon_cut.hpp"
#ifdef CHECK_SPINAS_FOUR_GLUON
#include "four_gluon.hpp"
#endif
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <set>
#include <sstream>
#include <stdexcept>

namespace {
using namespace hepcat::sm_loop;
using R=long double;
using C=std::complex<R>;
using spin=std::array<int,4>;
const std::vector<std::pair<R,R>> grid{{300,.3L},{500,-.4L},{800,.27L}};
void require(bool ok,const std::string& reason) {
    if (!ok) throw std::runtime_error(reason);
}
C read(std::istream& in) {
    R a,b;
    if (!(in>>a>>b)) throw std::runtime_error("Incomplete complex comparison");
    return {a,b};
}
void compare(R& peak,C result,C expected,const std::string& name) {
    const auto error=std::abs(result-expected)/std::max(1.L,std::abs(expected));
    if (!(error<2.e-9L)) {
        std::cerr<<name<<" expected "<<expected<<" found "<<result<<" residual "<<error<<'\n';
        throw std::runtime_error("Four-gluon comparison");
    }
    peak=std::max(peak,error);
}
// Evaluate D=Tr(ijkl)+Tr(lkji) on six color tuples using T=lambda/2.
// The last three tuples avoid a degeneracy of the first three under
// further decompositions into single and double traces.
C project(const gluon_color& v,const std::string& color) {
    const std::array<std::string,6> tuples{"1122","1212","1221","1144","1414","1441"};
    const auto k=std::find(tuples.begin(),tuples.end(),color)-tuples.begin();
    require(k<6,"Unexpected color");
    const int crossed=k%3==0?1:k%3==1?0:2;
    const C total=v[0]+v[1]+v[2];
    return k<3?(total-2.L*v[crossed])/4.L:(total-v[crossed])/8.L;
}
void poles(const four_gluon_spin& v,R s,R z,R mu,R a,R& peak) {
    const R pi=std::acos(-1.L);
    const R x[]{-s*(1-z)/2,s,-s*(1+z)/2};
    C sum{};
    for (auto b:v.born) sum+=b;
    compare(peak,sum,0,"Tree trace sum");
    for (unsigned i=0;i<3;++i) {
        const C b=v.born[i];
        C single=-22.L*b;
        // Each logarithm occurs for two complementary pairs. In order
        // j, the two legs across the trace are nonadjacent.
        for (unsigned j=0;j<3;++j) {
            const C log(std::log(mu*mu/std::abs(x[j])),x[j]>0?pi:0);
            single+=log*(4.L*v.born[j]-(i==j?C{}:6.L*b));
        }
        compare(peak,v.ir2[i],-12.L*a*b,"Double pole");
        compare(peak,v.ir[i],a*single,"Single pole");
    }
}
void rate(four_gluon_rate v,std::istream& in,R& peak,const std::string& why) {
    R born;
    require(bool(in>>born),"Missing Born square");
    compare(peak,v.born,born,why);
    for (auto x:{v.ir2,v.ir,v.loop}) compare(peak,x,read(in),why);
}
}
int main(int argc,char** argv) {
    const bool signed_only=argc==4 && std::string(argv[3])=="--signed-only";
    require(argc==3 || signed_only,"Supply models and checks directories");
    const hepcat::model sm(argv[1],1,"SM",4);
    const auto in=model_ew_inputs(sm);
    const auto alpha=model_alpha_s(sm);
    const auto points=evaluate_four_gluons(sm,in,grid);
    R uv=0,ward=0,soft=0,linear=0,circular=0,square=0,mg=0,leading=0,vanishing=0;
    for (unsigned i=0;i<grid.size();++i) {
        const auto e=grid[i].first,z=grid[i].second;
        const auto& p=points[i];
        uv=std::max(uv,p.uv);
        for (const auto& item:p.linear) poles(item.second,e*e,z,in.scale,alpha/(4*std::acos(-1.L)),soft);
        moment_detail::tensor_event event(sm,in,e*e,z,alpha);
        for (unsigned j=0;j<4;++j) {
            std::string s="xxtt";
            s[j]='q';
            const auto v=evaluate_four_gluon_spin(sm,event,s,uv);
            for (const auto& color:{v.born,v.ir2,v.ir,v.loop}) for (auto q:color)
                compare(ward,q,0,"Momentum replacement on "+s);
        }
        std::cout<<e<<" GeV, Born "<<p.average().born<<" interference "<<p.average().loop<<std::endl;
    }
    for (bool mad:{false,true}) {
        if (mad && signed_only) continue;
        const auto dir=std::filesystem::path(argv[2])/(mad?"gluon-elastic-madloop":"four-gluon-reference");
        for (std::string name:{"reference","circular","helicity","averaged","zero-born"}) {
            const bool zero=name=="zero-born";
            if (zero && !mad) continue;
            const bool avg=name=="averaged",lin=name=="reference";
            if (!avg && !zero && (name=="helicity")!=mad) continue;
            std::string line;
            std::ifstream f(dir/(name+".csv"));
            require(bool(std::getline(f,line)),"Unavailable "+dir.string()+"/"+name);
            std::set<std::tuple<R,std::string,std::string,spin>> records;
            while (std::getline(f,line)) {
                std::replace(line.begin(),line.end(),',',' ');
                std::istringstream row(line);
                R e,z,mu;
                require(bool(row>>e>>z>>mu) && std::abs(mu-in.scale)<1.e-9L,"Mismatched scale");
                const auto it=std::find(grid.begin(),grid.end(),std::make_pair(e,z));
                require(it!=grid.end(),"Bad point");
                const auto& p=points.at(it-grid.begin());
                spin h{};
                std::string color,label;
                if (!avg) {
                    if (!mad) row>>color;
                    if (lin) for (int i=0;i<4;++i) {char c;row>>c;label+=c;}
                    else for (auto& x:h) row>>x;
                }
                require(row && records.emplace(e,color,label,h).second,"Missing or duplicate spin");
                if (avg) rate(p.average(),row,mad?mg:square,name);
                else {
#ifdef CHECK_SPINAS_FOUR_GLUON
                    const auto v=lin?p.linear.at(label):four_gluon_project::process(p).amp(h);
#else
                    const auto v=lin?p.linear.at(label):p.helicity(h);
#endif
                    if (zero) {
                        R expected;
                        require(h[0]+h[1]!=h[2]+h[3],"Expected a helicity with zero tree");
                        require(bool(row>>expected) && expected>0,"Missing nonzero loop square");
                        for (const auto& col:{v.born,v.ir2,v.ir}) for (const auto& x:col)
                            compare(vanishing,x,0,"Born or pole on loop-induced helicity");
#ifdef CHECK_SPINAS_FOUR_GLUON
                        const auto value=four_gluon_project::process(p).finite_square(h);
#else
                        const auto value=finite_square(v);
#endif
                        compare(leading,value/expected,1,"Relative loop square");
                    } else if (mad) rate(color_sum(v),row,mg,name);
                    else for (auto& c:{v.born,v.ir2,v.ir,v.loop})
                        compare(lin?linear:circular,project(c,color),read(row),line);
                }
            }
            require(records.size()==(avg?3u:zero?30u:mad?48u:288u),"Incomplete "+dir.string()+"/"+name);
        }
    }
    std::cout<<"288 signed projections per basis "<<linear<<" "<<circular<<", averages "<<square
             <<", UV "<<uv<<", poles "<<soft<<", 12 momentum replacements "<<ward<<'\n';
    if (signed_only) std::cout<<"MadLoop comparison not requested\n";
    else std::cout<<"48 MadLoop interferences and three averages "<<mg
                  <<", 30 leading squares (relative) "<<leading<<", vanishing Born and poles "<<vanishing<<'\n';
}
