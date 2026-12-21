// Signed hh scattering with all model masses. Compare the virtual
// amplitude itself, including its absorptive part and pole coefficients.
#include "sm_higgs_formula.hpp"
#include "sm_scalar_master.hpp"
#ifdef CHECK_SPINAS_FOUR_HIGGS
#include "sm_higgs_spinas.hpp"
#endif
#include <algorithm>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <set>
#include <sstream>
#include <stdexcept>

using namespace hepcat::sm_loop;
using R=long double;
using C=ct_value::number;

int main(int argc,char** argv) try {
    if (argc!=3) throw std::invalid_argument("Supply the model directory and a four-Higgs reference");
    const hepcat::model sm(argv[1],1,"SM",4);
    const higgs_formula f(sm,4);
    std::ifstream file(argv[2]);
    std::string line;
    if (!std::getline(file,line) || line.find("energy,cosine,mu,born,")!=0)
        throw std::runtime_error("Missing independent scattering data");
    std::set<std::tuple<R,R,int>> seen;
    R worst=0,uv=0;
    auto compare=[&](C actual,C expected) {
        const R d=std::abs(actual-expected);
        if (!(d<3.e-10L)) {
            std::cerr<<line<<"\nActual "<<actual<<" expected "<<expected<<" error "<<d<<'\n';
            throw std::runtime_error("Four-Higgs comparison failed");
        }
        worst=std::max(worst,d);
    };
    while (std::getline(file,line)) {
        std::replace(line.begin(),line.end(),',',' ');
        std::istringstream row(line);
        R e,z,mu,b,u,v,w,U,V,p,r,i;
        if (!(row>>e>>z>>mu>>b>>u>>v>>w>>U>>V>>p>>r>>i) || !(row>>std::ws).eof())
            throw std::runtime_error("Invalid reference field");
        auto in=model_ew_inputs(sm);
        const int n=mu>1.5L*in.mz?2:1;
        in.scale=n*in.mz;
        compare(in.scale,mu);
        if (!(e>2*in.mh && std::abs(z)<1) || !seen.emplace(e,z,n).second)
            throw std::runtime_error("Bad or repeated scattering point");
        compare(u+U,p);compare(v+V,r);compare(w,i);
        const R s=e*e,P=std::sqrt(s/4-in.mh*in.mh);
#ifdef CHECK_SPINAS_FOUR_HIGGS
        higgs_spinas proc(sm,in);
        const R x=P*std::sqrt(1-z*z);
        const R a[]={e/2,0,0,P},d[]={e/2,0,0,-P};
        const R c[]={e/2,x,0,z*P},g[]={e/2,-x,0,-z*P};
        proc.set_momenta(a,d,c,g);
        const auto y=proc.result();
        compare(proc.amp2(),b*b/2);
        compare(proc.virtual_amp2(),b*r);
        proc.set_momenta(a,d,g,c);
        compare(proc.loop(),y.finite);
#else
        const R t=-2*P*P*(1-z),a=-2*P*P*(1+z);
        const auto y=f.evaluate(in,{s,t,a},collier_scalar_master).total;
        const auto crossed=f.evaluate(in,{s,a,t},collier_scalar_master);
        compare(crossed.total.finite,y.finite);
#endif
        compare(y.tree,b);compare(y.finite,{r,i});
        compare(y.uv,p);compare(y.uv,0);compare(y.ir,0);
        uv=std::max(uv,std::abs(y.uv));
        if (n==1 && z>0) std::cout<<std::setprecision(14)<<e<<" GeV, cos = "<<z
            <<", Born "<<y.tree<<", loop "<<y.finite<<'\n';
    }
    if (seen.size()!=12 || !file.eof()) throw std::runtime_error("Expected twelve independent rows");
    for (auto [e,z,n]:seen) if (!seen.count({e,-z,3-n}) || !seen.count({e,z,3-n}))
        throw std::runtime_error("Missing angle or scale partner");
    std::cout<<"12 signed scattering comparisons and exchanges. Maximum error "<<worst
             <<", UV remainder "<<uv<<'\n';
} catch (const std::exception& e) {std::cerr<<e.what()<<'\n';return 1;}
