// test_sm_elastic_pair models tests/checks
#ifdef CHECK_SPINAS_ELASTIC_PAIR
#include "elastic_pair.hpp"
#endif
#include "sm_elastic_pair.hpp"
#include "model.hpp"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <tuple>

using namespace hepcat;
using namespace hepcat::sm_loop;
namespace {
using R=long double;
using C=std::complex<R>;
using std::string;
using spin=std::array<int,4>;
using point=std::tuple<string,string,int,int>;
R worst=0;
void require(bool ok,const string& reason) {
    if (!ok) throw std::runtime_error(reason);
}
void compare(C x,C y,R scale,const string& name) {
    const R error=std::abs(x-y)/scale;
    if (!(scale>0 && error<3.e-10L)) {
        std::cerr<<name<<" computed "<<x<<" expected "<<y<<" scaled "<<error<<'\n';
        throw std::runtime_error(name);
    }
    worst=std::max(worst,error);
}
R angle(int E) {
    if (E==500) return .4L;
    if (E==800) return -.27L;
    throw std::runtime_error("Unknown test energy");
}

struct samples {
    const model& sm;
    std::map<point,elastic_pair_result> events;
    void sample(const string& b,const string& f,int scale) {
        auto in=model_ew_inputs(sm);
        in.scale=in.mz*scale;
#ifdef CHECK_SPINAS_ELASTIC_PAIR
        elastic_pair_project::process p(sm,b,in);
#else
        elastic_pair p(sm,b,in);
#endif
        const R m=p.mass(),pi=std::acos(-1.L);
        for (int E:{500,800}) {
            const R s=E*E,z=angle(E),k2=s/4-m*m;
#ifdef CHECK_SPINAS_ELASTIC_PAIR
            const R k=std::sqrt(k2),x=k*std::sqrt(1-z*z),e=E/2.L;
            const ldouble a[]{e,0,0,k},v[]{e,0,0,-k};
            const ldouble q[]{e,x,0,k*z},r[]{e,-x,0,-k*z};
            p.set_momenta(a,v,q,r);
            const auto result=p.result();
            compare(p.amp2(),result.born,result.born,"SPINAS spin average");
#else
            const auto result=p.evaluate(s,z);
#endif
            events.emplace(point{b,f,E,scale},result);
            auto cusp=[&](R cosh,bool timelike) {
                const R chi=std::acosh(cosh);
                return C(chi,timelike?-pi:0)/std::tanh(chi)-1.L;
            };
            const auto soft=in.alpha/pi*(cusp(s/(2*m*m)-1,true)
                +cusp(1+k2*(1-z)/(m*m),false)-cusp(1+k2*(1+z)/(m*m),false));
            for (int i:{-1,1}) for (int j:{-1,1}) for (int k:{-1,1}) for (int l:{-1,1}) {
                const spin h{i,j,k,l};
                const auto value=result.helicity(h);
                const R norm=std::abs(value.born);
                compare(value.loop.uv,0,norm,"UV cancellation");
                compare(value.loop.ir,soft*value.born,norm,"Elastic soft pole");
                if (scale==2) {
                    const auto first=events.at(point{b,f,E,1}).helicity(h);
                    compare(value.loop.finite-first.loop.finite,std::log(4.L)*value.loop.ir,norm,
                            "Scale variation");
                }
#ifdef CHECK_SPINAS_ELASTIC_PAIR
                compare(p.amp(h).loop.finite,value.loop.finite,norm,"SPINAS helicity");
#endif
            }
        }
    }

    void check(const string& path,bool madloop,bool sum) const {
        std::ifstream table(path);
        string line;
        require(bool(std::getline(table,line)),"Missing reference "+path);
        std::set<std::pair<point,spin>> seen;
        const auto in=model_ew_inputs(sm);
        while (std::getline(table,line)) {
            std::replace(line.begin(),line.end(),',',' ');
            std::istringstream row(line);
            string b,f,extra;
            R energy,z,mu,B,ir,ii,re,im;
            spin h{};
            row>>b>>f>>energy>>z>>mu;
            if (!sum) for (int& i:h) row>>i;
            row>>B>>ir>>ii>>re>>im;
            require(row && !(row>>extra),"Missing or extra fields in "+line);
            require(energy==500 || energy==800,"Unexpected energy");
            const int E=static_cast<int>(energy),scale=mu>1.5L*in.mz?2:1;
            require(std::abs(angle(E)-z)<1.e-14L && std::abs(mu/in.mz-scale)<1.e-14L,
                    "Unexpected angle or scale");
            const point key{b,f,E,scale};
            require(seen.emplace(key,h).second,"Duplicate spin or sample "+line);
            const auto& p=events.at(key);
            const auto a=p.helicity(sum?spin{-1,1,-1,1}:h);
            const auto v=sum?p.virt:madloop?(2*a.born)*a.loop:a.loop;
            const auto tree=sum?p.born:madloop?a.born*a.born:a.born;
            // This grid has nonzero Born amplitudes for all sixteen spins.
            // Normalize even the double mass suppression to its OWN Born.
            const R norm=std::abs(tree);
            compare(tree,B,norm,"Born "+line);
            compare(v.ir,C(ir,ii),norm,"IR "+line);
            compare(v.finite,C(re,im),norm,"Finite "+line);
        }
        require(seen.size()==(sum?12:192),"Incomplete reference "+path);
    }
};
} // namespace

int main(int argc,char** argv) try {
    require(argc==3,"Pass models and tests/checks");
    const model sm(argv[1],1,"SM",4);
    const string dir=argv[2];
    samples test{sm,{}};
    for (string i:{"e","m","l"}) for (int scale:{1,2}) test.sample(i,i,scale);
    test.check(dir+"/elastic-pair-madloop/helicity.csv",true,false);
    test.check(dir+"/elastic-pair-madloop/averaged.csv",true,true);
    test.check(dir+"/elastic-pair-reference/reference.csv",false,false);
    const auto x=sew_elastic_pair(sm,"e",{-1,1,-1,1});
    const auto in=model_ew_inputs(sm);
    auto read=[&](const amp_expression& a){return evaluate_pair_nlo_expression(a,sm,in,250000,.4L).finite;};
    compare(read(x.direct_born)+read(x.exchange_born),read(x.born),1,"Born exchange sign");
    compare(read(x.direct)+read(x.exchange),read(x.loop),1,"Virtual exchange sign");
    auto reject=[](auto run) {
        try {run();} catch (const std::invalid_argument&) {return;}
        throw std::runtime_error("Invalid input accepted");
    };
    reject([&]{sew_elastic_pair(sm,"ne",{-1,1,-1,1});});
    reject([&]{sew_elastic_pair(sm,"E",{-1,1,-1,1});});
    reject([&]{sew_elastic_pair(sm,"b",{-1,1,-1,1});});
    reject([&]{sew_elastic_pair(sm,"m",{-1,1,0,1});});
    reject([&]{sew_pair_nlo(sm,"e","e",{-1,1,-1,1});});
    reject([&]{sew_pair_virtual(sm,"e","e",{-1,1,-1,1});});
    std::cout<<"192 signed amplitudes, 192 MadLoop spin projections and 12 averages. "
             <<"Largest discrepancy per spin Born "<<worst<<'\n';
} catch (const std::exception& e) {std::cerr<<e.what()<<'\n';return 1;}
