#include "sm_gluon_triplet.hpp"
#include "model.hpp"
#ifdef CHECK_GLUON_TRIPLET
#include "three_gluon.hpp"
#endif
#include <algorithm>
#include <set>
#include <tuple>
#include <sstream>
#include <fstream>
#include <iostream>
#include <cmath>
#include <stdexcept>

using namespace hepcat::sm_loop;
using C=ct_value::number;
using R=long double;

namespace {
R maximum{};
void check(bool ok,const char* msg) {if (!ok) throw std::runtime_error(msg);}
void near(C x,C y) {
    const auto d=std::abs(x-y)/std::max(1.L,std::abs(y));
    if (!(d<3.e-12L)) {
        std::cerr<<"got "<<x<<" expected "<<y<<'\n';
        throw std::runtime_error("Three-gluon discrepancy");
    }
    maximum=std::max(d,maximum);
}
}
int main(int argc,char** argv) try {
    check(argc==3,"Supply models and reference directory");
    const hepcat::model sm(argv[1],1,"SM",4);
    const auto f=sew_gluon_triplet(sm);
    const auto ref=std::filesystem::path(argv[2]);
    std::string line;
    auto in=model_ew_inputs(sm);
    const auto alpha=model_alpha_s(sm);
    std::map<int,gluon_triplet_result> results;
#ifdef CHECK_GLUON_TRIPLET
    using namespace three_gluon_project;
    std::map<int,vertex> vertices;
    R sum=0;
    for (unsigned i=0;i<8;++i) for (unsigned j=0;j<8;++j) for (unsigned k=0;k<8;++k) {
        const auto c=structure(i,j,k);
        near(c,-structure(k,j,i));sum+=c*c;
    }
    near(sum,24);near(structure(0,1,2),1);
#endif
    for (int n:{1,2}) {
        in.scale=n*in.mz;
        results.emplace(n,evaluate_gluon_triplet(f,sm,in,alpha));
#ifdef CHECK_GLUON_TRIPLET
        vertices.try_emplace(n,sm,in,alpha);
#endif
    }
    std::ifstream quarks(ref/"flavors.csv");
    std::set<std::pair<int,std::string>> pieces;
    check(bool(std::getline(quarks,line)),"Missing quark coefficients");
    while (std::getline(quarks,line)) {
        std::replace(line.begin(),line.end(),',',' ');
        std::istringstream row(line);
        std::string q; R mu,m,u,l,a;
        check(bool(row>>q>>mu>>m>>u>>l>>a) && (row>>std::ws).eof(),"Bad quark row");
        const int n=mu>1.5L*in.mz?2:1;
        near(n*in.mz,mu);
        const auto& [x,y]=results.at(n).quarks.at(q);
        near(x.uv,u);near(x.finite,l);near(y.finite,a);
        check(pieces.emplace(n,q).second,"Duplicate quark");
    }
    check(pieces.size()==12 && quarks.eof(),"Missing flavors");
    std::ifstream data(ref/"reference.csv");
    std::set<std::tuple<int,bool,std::array<int,3>>> seen;
    check(bool(std::getline(data,line)),"Missing spin data");
    while (std::getline(data,line)) {
        std::replace(line.begin(),line.end(),',',' ');
        std::istringstream row(line);
        std::string branch;
        std::array<int,3> h;
        R mu;
        check(bool(row>>branch>>mu>>h[0]>>h[1]>>h[2]),"Bad spin data");
        const int n=mu>1.5L*in.mz?2:1;
        const bool angle=branch=="angle";
        near(mu,n*in.mz);
        check((angle || branch=="square") && seen.emplace(n,angle,h).second,"Duplicate or invalid spin");
        const C a(2,1),b(1,1);
#ifdef CHECK_GLUON_TRIPLET
        const std::array<cvector,3> v{cvector(1,0),cvector(0,a/2.L),cvector(-1.L/b,-a/b)};
        const auto r=vertices.at(n).stripped(h,angle,v);
        const auto color=vertices.at(n).amp(h,angle,v,1,0,2);
        near(color.finite,-r.total.finite);
        const auto flip=vertices.at(n).amp({h[1],h[0],h[2]},angle,{v[1],v[0],v[2]},1,0,2);
        near(flip.finite,r.total.finite);near(flip.tree,r.total.tree);
#else
        const auto r=gluon_triplet_project(results.at(n),h,angle,{a/2.L,a/(2.L*b),a/b});
#endif
        for (C actual:{r.total.tree,r.proper.uv,r.proper.ir,r.proper.finite,
                       r.total.uv,r.total.ir,r.total.finite}) {
            R x,y;
            check(bool(row>>x>>y),"Missing complex amplitude");
            near(actual,{x,y});
        }
        near(r.total.uv,0);near(r.total.finite,r.proper.finite+r.shift.finite);
        check((row>>std::ws).eof(),"Unexpected coefficient");
    }
    check(seen.size()==32 && data.eof(),"Incomplete three-gluon grid");
    std::cout<<"32 signed Feynman projections on both null branches and 12 separate quark checks. "
             <<"Largest scaled error "<<maximum<<'\n';
} catch (const std::exception& e) {std::cerr<<e.what()<<'\n';return 1;}
