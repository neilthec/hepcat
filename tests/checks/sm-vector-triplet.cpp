#include "sm_scalar_vectors.hpp"
#ifdef CHECK_SPINAS_ZWW
#include "zww.hpp"
#endif
#include <algorithm>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <set>
#include <tuple>
#include <stdexcept>

using namespace hepcat::sm_loop;
using R=long double;
using C=ct_value::number;

namespace {
R worst=0;
std::string spin;
void require(bool ok,const std::string& why) { if (!ok) throw std::runtime_error(why+" "+spin); }
void near(C value,C expected) {
    const auto d=std::abs(value-expected);
    if (!(d<2.e-11L)) {
        std::cerr<<spin<<" obtained "<<value<<" expected "<<expected<<'\n';
        throw std::runtime_error("Vector projection mismatch");
    }
    worst=std::max(worst,d);
}
#ifdef CHECK_SPINAS_ZWW
void check_basis(const zww_project::vertex& p,R h,R m) {
    using zww_project::matrix;
    const R e=h/2;
    const C k(0,std::sqrt((m-e)*(m+e))),i(0,1);
    const matrix x(0,1,1,0),y(0,-i,i,0),z(1,0,0,-1);
    const matrix X((k+e)/m,0,0,(k-e)/m),Y((k-e)/m,0,0,(k+e)/m);
    const auto& a=p.coefficients();
    for (const auto& [s,f]:a) {
        auto axis=[&](char tag,const matrix& fallback) {return tag=='x'?x:tag=='y'?y:fallback;};
        auto r=p.amp(axis(s[0],z),axis(s[1],X),axis(s[2],Y));
        near(r.tree,f.total.tree);near(r.uv,f.total.uv);
        near(r.ir,f.total.ir);near(r.finite,f.total.finite);
    }
    near(p.amp(x,X,x+y*i).finite,a.at("xLx").total.finite+i*a.at("xLy").total.finite);
    try {p.amp(x,matrix(e+k,0,0,e-k),y);} catch (const std::invalid_argument&) {return;}
    throw std::runtime_error("Accepted a nontransverse spin dyad");
}
#endif
} // namespace

int main(int argc,char** argv) try {
    require(argc==3,"Pass models and the ZWW reference table");
    const hepcat::model sm(argv[1],1,"SM",4);
    std::ifstream input(argv[2]);
    std::set<std::tuple<std::string,int,int>> seen;
    std::string line;
    require(std::getline(input,line) && line.find("spin,sector,mu,born_re,")==0,"Missing ZWW data");
#ifdef CHECK_SPINAS_ZWW
    std::map<std::pair<int,int>,zww_project::vertex> vertices;
#endif
    while (std::getline(input,line)) {
        std::replace(line.begin(),line.end(),',',' ');
        std::istringstream row(line);
        std::string sector;
        R mu;
        require(bool(row>>spin>>sector>>mu),"Bad ZWW sample");
        C target[8];
        for (auto& v:target) {
            R a,b;
            require(bool(row>>a>>b),"Incomplete ZWW coefficients");
            v={a,b};
        }
        require((row>>std::ws).eof(),"Unexpected coefficient");
        const auto s=sector=="full"?ew_sector::full:sector=="bosons"?ew_sector::bosons:ew_sector::fermions;
        require(s!=ew_sector::fermions || sector=="fermions","Bad sector");
        auto in=model_ew_inputs(sm);
        const int n=mu>in.mz*1.5L?2:1;
        in.scale=n*in.mz;
        near(mu,in.scale);
        require(seen.emplace(spin,int(s),n).second,"Duplicate ZWW coefficient");
#ifdef CHECK_SPINAS_ZWW
        auto [it,fresh]=vertices.try_emplace(std::make_pair(int(s),n),sm,in,s);
        if (fresh) check_basis(it->second,in.mz,in.mw);
        const auto& x=it->second.coefficients().at(spin);
#else
        const auto x=evaluate_vector_triplet(sew_vector_triplet(sm,spin,s),sm,in);
#endif
        near(x.total.tree,target[0]);near(x.proper.uv,target[1]);near(x.proper.finite,target[2]);
        near(x.shift.uv,target[3]);near(x.shift.finite,target[4]);near(x.total.uv,target[5]);
        near(x.total.ir,target[6]);near(x.total.finite,target[7]);
        near(x.total.finite,x.proper.finite+x.shift.finite);
        const R phi=std::acos(in.mz*in.mz/(2*in.mw*in.mw)-1),pi=std::acos(-1.L);
        near(x.total.ir,s==ew_sector::fermions?C{}:x.total.tree*in.alpha/(2*pi)*((phi-pi)/std::tan(phi)-1));
    }
    require(seen.size()==162 && input.eof(),"Missing ZWW entries");
    std::cout<<"162 signed Feynman projections. Largest absolute difference "<<worst<<" GeV\n";
} catch (const std::exception& e) {std::cerr<<e.what()<<'\n';return 1;}
