// test_sm_leptonic_current models tests/checks
#ifdef CHECK_SPINAS_LEPTONIC_CURRENT
#include "leptonic_current.hpp"
#endif
#include "sm_leptonic_current.hpp"
#include "model.hpp"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <iomanip>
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
std::map<std::pair<string,string>,R> errors;
std::pair<string,string> current;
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
    errors[current]=std::max(errors[current],error);
}
R angle(int E) {
    if (E==500) return .4L;
    if (E==800) return -.27L;
    throw std::runtime_error("Unknown test energy");
}

struct samples {
    const model& sm;
    std::map<point,leptonic_current_result> events;
    void sample(const string& b,const string& f,int scale) {
        current={b,f};
        auto in=model_ew_inputs(sm);
        in.scale=in.mz*scale;
#ifdef CHECK_SPINAS_LEPTONIC_CURRENT
        leptonic_current_project::process p(sm,b,f,in);
#else
        leptonic_current p(sm,b,f,in);
#endif
        const R m=p.initial_mass(),n=p.final_mass(),pi=std::acos(-1.L);
        for (int E:{500,800}) {
            const R s=E*E,z=angle(E),ki=(s-m*m)/(2*E),kf=(s-n*n)/(2*E);
#ifdef CHECK_SPINAS_LEPTONIC_CURRENT
            const R x=kf*std::sqrt(1-z*z);
            const ldouble u[]{ki,0,0,ki},v[]{E-ki,0,0,-ki};
            const ldouble q[]{kf,x,0,kf*z},r[]{E-kf,-x,0,-kf*z};
            p.set_momenta(u,v,q,r);
            const auto result=p.result();
            compare(p.amp2(),result.born,result.born,"SPINAS spin average");
#else
            const auto result=p.evaluate(s,z);
#endif
            events.emplace(point{b,f,E,scale},result);
            const R chi=std::acosh((m*m+n*n+2*ki*kf*(1-z))/(2*m*n));
            const R soft=in.alpha/(2*pi)*(chi/std::tanh(chi)-1);
            for (int i:{-1,1}) for (int j:{-1,1}) {
                const int sign=b==sm.particle(b).antiname?1:-1;
                const spin h{sign,i,sign,j};
                const auto value=result.helicity(h);
                const R norm=std::abs(value.born);
                compare(value.loop.uv,0,norm,"UV cancellation");
                compare(value.loop.ir,soft*value.born,norm,"Spacelike soft pole");
                if (scale==2) {
                    const auto first=events.at(point{b,f,E,1}).helicity(h);
                    compare(value.loop.finite-first.loop.finite,std::log(4.L)*value.loop.ir,norm,
                            "Scale variation");
                }
#ifdef CHECK_SPINAS_LEPTONIC_CURRENT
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
            current={b,f};
            const point key{b,f,E,scale};
            require(seen.emplace(key,h).second,"Duplicate spin or sample "+line);
            const auto& p=events.at(key);
            const auto a=p.helicity(sum?spin{-1,1,-1,1}:h);
            const auto v=sum?p.virt:madloop?(2*a.born)*a.loop:a.loop;
            const auto tree=sum?p.born:madloop?a.born*a.born:a.born;
            // This grid has nonzero Born amplitudes for all four spins.
            // Normalize even the double mass suppression to its OWN Born.
            const R norm=std::abs(tree);
            compare(tree,B,norm,"Born "+line);
            compare(v.ir,C(ir,ii),norm,"IR "+line);
            compare(v.finite,C(re,im),norm,"Finite "+line);
        }
        require(seen.size()==(sum?24:96),"Incomplete reference "+path);
    }
};
} // namespace

int main(int argc,char** argv) try {
    const bool negative=argc==4 && string(argv[3])=="--conjugate";
    require(argc==3 || negative,"Pass models and tests/checks [--conjugate]");
    const model sm(argv[1],1,"SM",4);
    const string dir=argv[2];
    samples test{sm,{}};
    for (string i:{"e","m","l"}) for (string j:{"e","m","l"}) if (i!=j)
        for (int scale:{1,2}) test.sample(negative?sm.antiparticle(i):i,negative?sm.antiparticle(j):j,scale);
    test.check(dir+"/leptonic-current-madloop/helicity.csv",true,false);
    test.check(dir+"/leptonic-current-madloop/averaged.csv",true,true);
    test.check(dir+"/leptonic-current-reference/reference.csv",false,false);
    auto reject=[](auto run) {
        try {run();} catch (const std::invalid_argument&) {return;}
        throw std::runtime_error("Invalid input accepted");
    };
    reject([&]{sew_leptonic_current(sm,"E","m",{1,-1,-1,1});});
    reject([&]{sew_leptonic_current(sm,"e","e",{-1,1,-1,1});});
    reject([&]{sew_leptonic_current(sm,"ne","l",{-1,1,-1,1});});
    reject([&]{sew_leptonic_current(sm,"e","b",{-1,1,-1,1});});
    reject([&]{sew_leptonic_current(sm,"m","l",{-1,1,0,1});});
    require(sew_leptonic_current(sm,"m","l",{-1,1,1,1}).loop.plain_text()=="0","Wrong neutrino spin");
    if (negative) for (const auto& [key,value]:errors)
        std::cout<<"Verified pair "<<key.first<<" "<<key.second<<" "<<std::setprecision(17)<<value<<" 16 4\n";
    std::cout<<"96 signed amplitudes, 96 MadLoop spin projections and 24 averages. "
             <<"Largest discrepancy per spin Born "<<worst<<'\n';
} catch (const std::exception& e) {std::cerr<<e.what()<<'\n';return 1;}
