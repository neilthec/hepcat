// Signed hh scattering with all model masses. Compare the virtual
// amplitude itself, including its absorptive part and pole coefficients.
#include "sm_higgs_formula.hpp"
#include "sm_scalar_master.hpp"
#include "reduce.hpp"
#ifdef CHECK_SPINAS_FOUR_HIGGS
#include "sm_higgs_spinas.hpp"
#endif
#include <algorithm>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <set>
#include <map>
#include <sstream>
#include <stdexcept>

using namespace hepcat::sm_loop;
using R=long double;
using C=ct_value::number;

int main(int argc,char** argv) try {
    if (argc!=3) throw std::invalid_argument("Supply the model directory and a four-Higgs reference");
    const hepcat::model sm(argv[1],1,"SM",4);
    const higgs_formula f(sm,4);
    // Inspect the final symbolic DAG, including subexpressions used by
    // generated C++. Negative powers involving a scattering variable must
    // refer to a physical one-Higgs channel, never a Gram determinant.
    hepcat::Algebra algebra;
    const auto id=hepcat::validation_detail::import_expression(algebra,f.renormalized());
    std::set<unsigned> allowed;
    for (const char* name:{"s12","s13","s14"})
        allowed.insert(algebra.add({algebra.atom(name),algebra.mul({algebra.integer(-1),
                       algebra.pow(algebra.atom("Mh"),2)})}));
    std::map<unsigned,bool> deps;
    auto check=[&](auto& self,unsigned k)->bool {
        if (auto it=deps.find(k);it!=deps.end()) return it->second;
        const auto& node=algebra.node(k);
        bool varies=node.head=="s12" || node.head=="s13" || node.head=="s14";
        for (auto arg:node.args) varies|=self(self,arg);
        mpq_class q;
        if (varies && node.head=="Power" && algebra.number(node.args[1],q) &&
             q<0 && !allowed.count(node.args[0]))
            throw std::runtime_error("Nonexchange denominator: "+algebra.format(node.args[0]));
        return deps[k]=varies;
    };
    check(check,id);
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
    // Check the actual singular surface as well as the independent
    // near-endpoint samples. Recompute both orderings and approach from
    // finite transverse momentum, keeping the physical external masses.
    R continuity=0;
    for (R e:{300.L,500.L,800.L}) {
        auto in=model_ew_inputs(sm);
        const R s=e*e,q=s/4-in.mh*in.mh;
        auto evaluate=[&](R t,bool swap) {
#ifdef CHECK_SPINAS_FOUR_HIGGS
            higgs_spinas proc(sm,in);
            const R p=std::sqrt(q),pz=p+t/(2*p),x=std::sqrt(-t*(1+t/(4*q)));
            const R a[]={e/2,0,0,p},b[]={e/2,0,0,-p};
            const R c[]={e/2,x,0,pz},d[]={e/2,-x,0,-pz};
            proc.set_momenta(a,b,swap?d:c,swap?c:d);
            return proc.result();
#else
            const R u=-4*q-t;
            return f.evaluate(in,{s,swap?u:t,swap?t:u},collier_scalar_master).total;
#endif
        };
        const auto exact=evaluate(0,false);
        for (R t:{0.L,-1.e-19L,-1.e-12L,-1.e-8L}) for (bool swap:{false,true}) {
            const auto value=evaluate(t,swap);
            compare(value.uv,0); compare(value.ir,0);
            const R error=std::abs(value.finite-exact.finite);
            if (!(error<3.e-12L)) throw std::runtime_error("Discontinuous zero transfer");
            continuity=std::max(continuity,error);
        }
    }
    // At the external threshold both transfers vanish. Check the
    // value and the approach from above, allowing the square-root cut.
    {
        const auto in=model_ew_inputs(sm);
        auto at=[&](R p){
            const R e=std::sqrt(in.mh*in.mh+p*p);
#ifdef CHECK_SPINAS_FOUR_HIGGS
            higgs_spinas proc(sm,in);
            const R a[]={e,0,0,p},b[]={e,0,0,-p};
            proc.set_momenta(a,b,a,b);
            return proc.result();
#else
            return f.evaluate(in,{4*e*e,0,-4*p*p},collier_scalar_master).total;
#endif
        };
        const auto limit=at(0);
        compare(limit.uv,0); compare(limit.ir,0);
        if (!(std::abs(at(.0003L).finite-limit.finite)<1.e-6L))
            throw std::runtime_error("Incorrect two-Higgs threshold value");
    }
    std::cout<<"24 forward and backward evaluations, maximum change "<<continuity<<'\n';
    std::cout<<"12 signed scattering comparisons and exchanges. Maximum error "<<worst
             <<", UV remainder "<<uv<<'\n';
} catch (const std::exception& e) {std::cerr<<e.what()<<'\n';return 1;}
