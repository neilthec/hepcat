#include "sm_higgs_formula.hpp"
#include "sm_triangle.hpp"
#ifdef CHECK_SPINAS_CUBIC
#include "cubic.hpp"
#endif
#include <algorithm>
#include <cmath>
#include <iostream>
#include <set>
#include <fstream>
#include <sstream>
#include <stdexcept>

using namespace hepcat::sm_loop;
namespace {
using C=ct_value::number;
using R=long double;
void check(bool result,const std::string& message) {
    if (!result) throw std::runtime_error(message);
}
template<class F> void rejects(F f) {
    try { f(); } catch (const std::logic_error&) {return;}
    throw std::runtime_error("Accepted a singular or invalid point");
}
void compare(C actual,C target,R& worst,R scale=1) {
    const R d=std::abs(actual-target)/scale;
    check(d<2.e-12L,"Scalar comparison failed with error "+std::to_string(double(d)));
    worst=std::max(worst,d);
}
template<class F> void read(const std::string& file,const std::string& header,F check_row) {
    std::ifstream in(file);
    std::string line;
    check(std::getline(in,line) && line==header,"Missing table "+file);
    while (std::getline(in,line)) {
        std::replace(line.begin(),line.end(),',',' ');
        std::istringstream row(line);
        check_row(row);
        check((row>>std::ws).eof(),"Extra field in "+file);
    }
    check(in.eof(),"Read error in "+file);
}
} // namespace

int main(int argc,char** argv) try {
    check(argc==3,"Pass the model directory and reference folder");
    const hepcat::model sm(argv[1],1,"SM",4);
    const std::string path=argv[2];
    R masters=0,vertices=0;
    std::set<std::pair<R,R>> points;
    read(path+"/triangles.csv","mass2,s,re,im",[&](auto& row) {
        R a,s,r,i;
        check(bool(row>>a>>s>>r>>i) && points.emplace(a,s).second,"Bad triangle control");
        const auto c=finite_triangle(s,s,s,a,a,a);
        compare(c.real(),r,masters,std::abs(r));
        compare(c.imag(),i,masters,i?std::abs(i):1);
        for (const R factor:{.0001L,10000.L})
            compare(factor*finite_triangle(s*factor,s*factor,s*factor,a*factor,a*factor,a*factor),
                    c,masters,std::abs(c));
    });
    check(points.size()==17,"Incomplete scalar master test");
    rejects([]{finite_triangle(3,3,3,1,1,1);});
    const R pi=std::acos(-1.L);
    compare(finite_triangle(4,4,4,1,1,1).imag(),-pi*pi/std::sqrt(12.L),masters);
    compare(finite_triangle(1.e-17L,1.e-17L,1.e-17L,1,1,1),-.5L,masters);
    std::set<std::pair<std::string,int>> samples;
    read(path+"/reference.csv","sector,mu,born,proper_uv,proper_re,proper_im,ct_uv,ct_re,uv,ir,re,im",
         [&](auto& row) {
        std::string name;
        R mu,b,u,r,i,v,k,uv,ir,re,im;
        check(bool(row>>name>>mu>>b>>u>>r>>i>>v>>k>>uv>>ir>>re>>im),"Bad vertex control");
        const auto group=name=="bosons"?ew_sector::bosons:name=="fermions"?
                         ew_sector::fermions:ew_sector::full;
        check(group!=ew_sector::full || name=="full","Unexpected sector");
        auto in=model_ew_inputs(sm);
        const int n=mu>1.5L*in.mz?2:1;
        check(samples.emplace(name,n).second,"Duplicate vertex control");
        in.scale*=n;
        compare(in.scale,mu,vertices,mu);
        const higgs_formula f(sm,3,group);
        check(f.renormalized().mathematica_compact().find("LoopC0")!=std::string::npos,
              "Missing triangle");
        auto x=f.evaluate(in,{});
#ifdef CHECK_SPINAS_CUBIC
        if (group==ew_sector::full) {
            const cubic_project::vertex h(sm,in);
            auto p=cubic_project::example(in.mh);
            x=h.evaluate(p);
            std::swap(p[0],p[2]);
            compare(h.evaluate(p).total.finite,x.total.finite,vertices);
            p[1]=p[0];
            rejects([&]{h.evaluate(p);});
            p[1]=p[0]*2;
            rejects([&]{h.evaluate(p);});
        }
#endif
        compare(x.total.tree,b,vertices);
        compare(x.bare.loop.uv,u,vertices);
        compare(x.bare.loop.finite,{r,i},vertices);
        compare(x.counterterm.uv,v,vertices);
        compare(x.counterterm.finite,k,vertices);
        compare(x.total.uv,uv,vertices);
        compare(x.total.ir,ir,vertices);
        compare(x.total.finite,{re,im},vertices);
        if (im) compare(x.total.finite.imag(),im,vertices,std::abs(im));
    });
    check(samples.size()==6,"Missing sector or scale");
    std::cout<<"17 triangle controls, maximum scaled error "<<masters
             <<". Six signed Feynman projections, maximum error "<<vertices<<'\n';
} catch (const std::exception& e) {std::cerr<<e.what()<<'\n';return 1;}
