#include "sm_scalar_vectors.hpp"
#ifdef CHECK_SPINAS_HVV
#include "hvv.hpp"
#endif
#include <algorithm>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <set>
#include <tuple>

using namespace hepcat::sm_loop;
using R=long double;
using C=ct_value::number;
namespace {
R worst=0;
void require(bool ok,const char* why) { if (!ok) throw std::runtime_error(why); }
void near(C value,C expected) {
    const auto d=std::abs(value-expected);
    require(d<2.e-11L,"Massive vector projection mismatch");
    worst=std::max(worst,d);
}
#ifdef CHECK_SPINAS_HVV
void check_basis(const hvv_project::vertex& p,R h,R m) {
    using hvv_project::matrix;
    const R e=h/2;
    const C k(0,std::sqrt((m-e)*(m+e))),i(0,1);
    const matrix q(e+k,0,0,e-k),r(e-k,0,0,e+k);
    const matrix x(0,1,1,0),y(0,-i,i,0);
    const matrix X((k+e)/m,0,0,(k-e)/m),Y((k-e)/m,0,0,(k+e)/m);
    const matrix a[]={X,x,y},b[]={Y,x,y};
    for (int j=0;j<3;++j) for (int t=0;t<3;++t) {
        auto c=p.amp(q,r,a[j],b[t]);
        auto expect=j==t?p.coefficient(!j).total:ct_value{};
        near(c.tree,expect.tree);near(c.uv,expect.uv);
        near(c.ir,expect.ir);near(c.finite,expect.finite);
        near(p.amp(r,q,b[t],a[j]).finite,c.finite);
    }
    const auto c=p.amp(q,r,X+x*i,Y+x);
    near(c.finite,p.coefficient(true).total.finite+i*p.coefficient(false).total.finite);
    try {p.amp(q,r,q,y);} catch (const std::invalid_argument&) {return;}
    throw std::runtime_error("Accepted a nontransverse vector");
}
#endif
}
int main(int argc,char** argv) try {
    require(argc==3,"Pass models and the hVV reference table");
    const hepcat::model sm(argv[1],1,"SM",4);
    std::ifstream input(argv[2]);
    std::set<std::tuple<std::string,bool,int,int>> seen;
    std::string line;
    require(std::getline(input,line) && line.find("vector,spin,sector,mu,born,")==0,"Missing hVV data");
    while (std::getline(input,line)) {
        std::replace(line.begin(),line.end(),',',' ');
        std::istringstream row(line);
        std::string v,projection,sector;
        R mu,b,u,f,g,k,a,uv,ir,re,im;
        require(bool(row>>v>>projection>>sector>>mu>>b>>u>>f>>g>>k>>a>>uv>>ir>>re>>im)
                && (row>>std::ws).eof(),"Bad hVV reference");
        require((v=="Z" || v=="W") && (projection=="LL" || projection=="TT"),"Bad external state");
        const auto s=sector=="full"?ew_sector::full:sector=="bosons"?ew_sector::bosons:ew_sector::fermions;
        require(s!=ew_sector::fermions || sector=="fermions","Bad sector");
        auto in=model_ew_inputs(sm);
        const int n=mu>in.mz*1.5L?2:1;
        in.scale=n*in.mz;
        near(mu,in.scale);
        const bool l=projection=="LL";
        require(seen.emplace(v,l,int(s),n).second,"Duplicate hVV coefficient");
        const std::string field=v=="W"?"W+":"Z";
#ifdef CHECK_SPINAS_HVV
        const hvv_project::vertex p(sm,field,in,s);
        const auto x=p.coefficient(l);
        if (l) check_basis(p,in.mh,v=="Z"?in.mz:in.mw);
#else
        const auto y=sew_scalar_vectors(sm,field,l,s);
        const auto x=evaluate_scalar_vectors(y,sm,in);
#endif
        near(x.total.tree,b);near(x.proper.uv,u);near(x.proper.finite,{f,g});
        near(x.shift.uv,k);near(x.shift.finite,a);
        near(x.total.uv,uv);near(x.total.ir,ir);near(x.total.finite,{re,im});
        near(x.total.finite,x.proper.finite+x.shift.finite);
        if (v=="W" && s!=ew_sector::fermions) {
            const R phi=std::acos(in.mh*in.mh/(2*in.mw*in.mw)-1);
            const R pi=std::acos(-1.L);
            near(x.total.ir,b*in.alpha/(2*pi)*((phi-pi)/std::tan(phi)-1));
        }
    }
    require(seen.size()==24 && input.eof(),"Missing hVV entries");
    std::cout<<"24 signed Feynman projections. Largest absolute difference "<<worst<<" GeV\n";
} catch (const std::exception& e) {std::cerr<<e.what()<<'\n';return 1;}
