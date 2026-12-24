// test_sm_semileptonic_current models tests/checks
#ifdef CHECK_SPINAS_SEMILEPTONIC_CURRENT
#include "semileptonic_current.hpp"
#endif
#include "sm_semileptonic_current.hpp"
#include "model.hpp"
#include "sm_gluon_cut.hpp"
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
    std::map<point,semileptonic_current_result> events;
    void sample(const string& b,const string& f,int scale) {
        current={b,f};
        const bool reverse=sm.particle(b).color==3;
        auto in=model_ew_inputs(sm);
        in.scale=in.mz*scale;
#ifdef CHECK_SPINAS_SEMILEPTONIC_CURRENT
        semileptonic_current_project::process p(sm,b,f,in);
#else
        semileptonic_current p(sm,b,f,in);
#endif
        const R m=p.lepton_mass(),u=p.up_mass(),d=p.down_mass(),pi=std::acos(-1.L);
        for (int E:{500,800}) {
            const R s=E*E,z=angle(E),ki=(s-m*m)/(2*E);
            const R kf=std::sqrt((s-(u+d)*(u+d))*(s-(u-d)*(u-d)))/(2*E);
            const R eu=(s+u*u-d*d)/(2*E),ed=E-eu;
#ifdef CHECK_SPINAS_SEMILEPTONIC_CURRENT
            const R x=kf*std::sqrt(1-z*z);
            const ldouble pa[]{ki,0,0,ki},pb[]{E-ki,0,0,-ki};
            const ldouble pc[]{eu,x,0,kf*z},pd[]{ed,-x,0,-kf*z};
            if (reverse) {
                const ldouble a[]{eu,0,0,kf},b[]{ed,0,0,-kf};
                const R y=ki*std::sqrt(1-z*z);
                const ldouble c[]{ki,y,0,ki*z},d[]{E-ki,-y,0,-ki*z};
                p.set_momenta(a,b,c,d);
            } else p.set_momenta(pa,pb,pc,pd);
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
            const auto top=cusp(((E-ki)*eu+ki*kf*z)/(m*u),false);
            const auto bottom=cusp(((E-ki)*ed-ki*kf*z)/(m*d),false);
            const auto pair=cusp((s-u*u-d*d)/(2*u*d),true);
            const auto soft_ew=in.alpha/(2*pi)*(2.L/3*top+1.L/3*bottom-2.L/9*pair);
            const auto soft_qcd=model_alpha_s(sm)/(2*pi)*(4.L/3)*pair;
            for (int i:{-1,1}) for (int j:{-1,1}) for (int k:{-1,1}) {
                const int sign=sm.particle(b).name==b?-1:1;
                const spin h=reverse?spin{j,k,sign,i}:spin{sign,i,j,k};
                const auto v=result.helicity(h);
                const R norm=std::abs(v.born);
                compare(v.ew.uv,0,norm,"EW UV");
                compare(v.qcd.uv,0,norm,"QCD UV");
                compare(v.ew.ir,soft_ew*v.born,norm,"Three-charge soft pole");
                compare(v.qcd.ir,soft_qcd*v.born,norm,"Quark soft pole");
                if (scale==2) {
                    const auto first=events.at(point{b,f,E,1}).helicity(h);
                    compare(v.ew.finite-first.ew.finite,std::log(4.L)*v.ew.ir,norm,"EW scale variation");
                    compare(v.qcd.finite-first.qcd.finite,std::log(4.L)*v.qcd.ir,norm,"QCD scale variation");
                }
#ifdef CHECK_SPINAS_SEMILEPTONIC_CURRENT
                compare(p.amp(h).ew.finite,v.ew.finite,norm,"SPINAS EW helicity");
                compare(p.amp(h).qcd.finite,v.qcd.finite,norm,"SPINAS QCD helicity");
#endif
            }
        }
    }

    void check(const string& path,bool qcd,bool madloop,bool sum) const {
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
            const auto loop=qcd?a.qcd:a.ew;
            const auto v=sum?(qcd?p.qcd:p.ew):madloop?(6*a.born)*loop:loop;
            const auto tree=sum?p.born:madloop?3*a.born*a.born:a.born;
            // This grid has nonzero Born amplitudes for all eight spins.
            // Normalize even the double mass suppression to its OWN Born.
            const R norm=std::abs(tree);
            compare(tree,B,norm,"Born "+line);
            compare(v.ir,C(ir,ii),norm,"IR "+line);
            compare(v.finite,C(re,im),norm,"Finite "+line);
        }
        require(seen.size()==(sum?72:576),"Incomplete reference "+path);
    }
};
} // namespace

int main(int argc,char** argv) try {
    const bool inverse=argc==4 && string(argv[3])=="--inverse";
    require(argc==3 || inverse,"Pass models and tests/checks [--inverse]");
    const model sm(argv[1],1,"SM",4);
    const string dir=argv[2];
    samples test{sm,{}};
    for (string i:{"e","m","l"}) for (string j:{"u","c","t"})
        for (int scale:{1,2}) {
            const auto& a=inverse?j:i;
            const auto& b=inverse?i:j;
            test.sample(a,b,scale);
            test.sample(sm.antiparticle(a),sm.antiparticle(b),scale);
        }
    for (string sector:{"ew","qcd"}) {
        const auto mg=dir+"/semileptonic-current-madloop/"+sector;
        const bool qcd=sector=="qcd";
        test.check(dir+"/semileptonic-current-reference/"+sector+".csv",qcd,false,false);
        test.check(mg+"-helicity.csv",qcd,true,false);
        test.check(mg+"-averaged.csv",qcd,true,true);
    }
    // Inspect the full symbolic sum and vary only the strong coupling.
    const string beam=inverse?"t":"e",field=inverse?"e":"t";
    const auto formula=sew_semileptonic_current(sm,beam,field,{-1,1,-1,1});
    const auto in=model_ew_inputs(sm);
    const R alpha=model_alpha_s(sm);
    auto get=[&](const amp_expression& f,R coupling) {
        return evaluate_pair_nlo_expression(f,sm,in,250000,.4L,coupling);
    };
    current={beam,field};
    const auto spin0=test.events.at(point{beam,field,500,1}).helicity({-1,1,-1,1});
    compare(get(formula.loop,alpha).finite,spin0.ew.finite+spin0.qcd.finite,1,"Coherent sum");
    compare(get(formula.loop,0).finite,spin0.ew.finite,1,"Zero strong coupling");
    compare(get(formula.qcd,2*alpha).finite,2.L*spin0.qcd.finite,1,"Strong coupling scaling");
    auto reject=[](auto run) {
        try {run();} catch (const std::invalid_argument&) {return;}
        throw std::runtime_error("Invalid input accepted");
    };
    reject([&]{sew_semileptonic_current(sm,"e","d",{-1,1,-1,1});});
    reject([&]{sew_semileptonic_current(sm,"ne","u",{-1,1,-1,1});});
    reject([&]{sew_semileptonic_current(sm,"e","T",{-1,1,-1,1});});
    reject([&]{sew_semileptonic_current(sm,"m","c",{-1,1,0,1});});
    require(sew_semileptonic_current(sm,"M","C",{-1,1,1,1}).loop.plain_text()=="0","Wrong neutrino spin");
    if (inverse) for (const auto& [key,value]:errors)
        std::cout<<"Verified pair "<<key.first<<" "<<key.second<<" "<<std::setprecision(17)<<value<<" 32 4\n";
    std::cout<<"1152 signed amplitudes, 1152 MadLoop spin projections and 144 averages. "
             <<"Largest discrepancy per spin Born "<<worst<<'\n';
} catch (const std::exception& e) {std::cerr<<e.what()<<'\n';return 1;}
