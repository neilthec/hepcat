// test_sm_pair_gluon models
//   [--reference tests/checks/pair-gluon-reference/reference.csv
//    --legacy tests/checks/open-madloop/virtual.csv
//    --madloop tests/checks/pair-gluon-madloop]  (choose one at a time)
// --native or --shell instead of --madloop retains the raw finite residual.
// Use --madloop-neutrino or --reference-neutrino for the neutrino tables.
#ifdef CHECK_SPINAS_PAIR_GLUON
#include "pair_gluon.hpp"
#endif
#include "sm_pair_gluon.hpp"
#include "sm_gluon_cut.hpp"
#include "sm_pair_vertex.hpp"
#include "model.hpp"
#include "validation_numeric.hpp"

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
const R pi=std::acos(-1.L);
R worst{};
void check(bool pass,const string& what) {
    if (!pass) throw std::runtime_error(what);
}
void compare(C actual,C expected,R scale,const string& what,R limit=3.e-10L) {
    const R error=std::abs(actual-expected)/scale;
    if (!(scale>0 && error<limit)) {
        std::cerr<<what<<" computed "<<actual<<" expected "<<expected<<" scaled "<<error<<'\n';
        throw std::runtime_error(what);
    }
    worst=std::max(error,worst);
}
template<class F> void read(const string& path,F test) {
    std::ifstream input(path);
    string line;
    check(bool(std::getline(input,line)),"Missing file "+path);
    unsigned n=1;
    while (std::getline(input,line)) {
        ++n;
        std::replace(line.begin(),line.end(),',',' ');
        std::istringstream row(line);
        try {
            test(row);
            string extra;
            check(row && !(row>>extra),"Missing or extra fields");
        } catch (const std::exception& e) {
            throw std::runtime_error(path+" row "+std::to_string(n)+" "+line+" "+e.what());
        }
    }
}

void projection(const model& sm) {
    auto in=model_ew_inputs(sm);
    const auto alpha=model_alpha_s(sm);
    const auto params=validation::model_parameters(sm);
    unsigned pairs=0,slots=0;
    for (string beam:{"e","m","l","ne","nm","nl"}) for (string q:{"u","d","c","s","b","t"}) {
        const auto p=pair_gluon(sm,beam,q,in,alpha);
        const bool neutral=sm.particle(beam).mass=="0";
        const R m=params.at(sm.particle(q).mass).real();
        const R s=250000,z=.4L,beta=std::sqrt(1-4*m*m/s);
        const R cf=4.L/3, norm=alpha*cf/(4*pi);
        const auto event=p.evaluate(s,z);
        // Massive, timelike soft cusp including the absorptive part.
        const auto soft=norm*((1+beta*beta)/beta*C(2*std::acosh(std::sqrt(s)/(2*m)),-pi)-2.L);
        check(event.born>0,"Positive Born sum");
        const R y=std::acosh(std::sqrt(s)/(2*m));
        const auto real=integrated_soft_rapidity(y,y,1,in.scale);
        compare(event.virt.single_pole,-2*norm*event.born*real.single_pole,event.born,"Real soft cancellation");
        if (!neutral) {
            const auto point=make_two_mass_photon(sm,beam,q,s,in);
            compare(event.born,point.born(z),event.born,"Independent spin sum");
        }
        auto higher=in;
        higher.scale*=2;
        const auto changed=evaluate_pair_gluon(sm,beam,q,higher,alpha,s,z);
        const auto half=evaluate_pair_gluon(sm,beam,q,in,alpha/2,s,z);
        for (unsigned i=0;i<16;++i) {
            spin h;
            for (unsigned j=0;j<4;++j) h[j]=i&(8>>j)?1:-1;
            const auto a=event.helicity(h);
            if (neutral && (h[0]!=-1 || h[1]!=1)) {
                check(a.born==0 && a.loop.finite==C{} && a.loop.single_pole==C{},"Wrong neutrino chirality");
                continue;
            }
            const auto f=sew_pair_gluon(sm,beam,q,h);
            const auto b=evaluate_pair_gluon_expression(f.born,sm,in,alpha,s,z);
            const auto v=evaluate_pair_gluon_expression(f.loop,sm,in,alpha,s,z);
            const R scale=std::sqrt(event.born);
            compare(b.finite,a.born,scale,"Symbolic Born");
            compare(v.finite,a.loop.finite,scale,"Symbolic finite");
            compare(v.ir,a.loop.single_pole,scale,"Symbolic IR");
            check(a.loop.uv==C{} && a.loop.double_pole==C{} && v.uv==C{},"UV or double pole");
            compare(a.loop.single_pole,soft*a.born,scale,"Complex soft pole");
            compare(changed.helicity(h).loop.finite,a.loop.finite+std::log(4.L)*v.ir,scale,"Scale variation");
            compare(2.L*half.helicity(h).loop.finite,v.finite,scale,"Strong coupling power");
            if (!i || (neutral && i==4)) {
                check(!f.loop.latex().empty() && f.loop.mathematica().find("LoopPair")!=string::npos,
                      "Expected an exportable analytic loop");
            }
            ++slots;
        }
        ++pairs;
    }
    check(pairs==36 && slots==360,"Incomplete pair scan");
    auto reject=[](auto run){
        try { run(); } catch (const std::invalid_argument&) {return;}
        throw std::runtime_error("Invalid input accepted");
    };
    reject([&]{pair_gluon(sm,"e","m",in,alpha);});
    reject([&]{pair_gluon(sm,"u","b",in,alpha);});
    reject([&]{pair_gluon(sm,"e","b",in,-1);});
    const auto p=pair_gluon(sm,"e","b",in,alpha);
    reject([&]{p.evaluate(4*in.masses[1]*in.masses[1],0);});
    reject([&]{p.evaluate(in.mz*in.mz,0);});
    reject([&]{p.evaluate(-100,0);});
    reject([&]{p.evaluate(250000,1);});
    reject([&]{sew_pair_gluon(sm,"e","u",{0,-1,1,1});});
    std::cout<<pairs<<" annihilations, "<<slots<<" symbolic helicities. Maximum scaled error "<<worst<<'\n';
}

struct sample {
    const model& sm;
    ew_inputs in;
    R alpha;
    bool neutral;
    std::map<std::tuple<string,string,R,R,R>,pair_gluon_result> values;
    sample(const model& sm,bool n):sm(sm),in(model_ew_inputs(sm)),alpha(model_alpha_s(sm)),neutral(n) {}
    const pair_gluon_result& get(const string& beam,const string& q,R e,R z,R mu) {
        check((neutral ? (beam=="ne" || beam=="nm" || beam=="nl") :
              (beam=="e" || beam=="m" || beam=="l")) && q.size()==1 &&
              string("udcsbt").find(q)!=string::npos,"Unexpected species");
        check((e==500 && z==.4L) || (e==800 && z==-.27L),"Unexpected sample");
        const R multiple=mu>1.5L*in.mz ? 2:1;
        compare(mu,multiple*in.mz,in.mz,"Scale");
        auto [it,fresh]=values.try_emplace({beam,q,e,z,multiple});
        if (fresh) {
            auto params=in;
            params.scale=multiple*in.mz;
#ifdef CHECK_SPINAS_PAIR_GLUON
            pair_gluon_project::process project(sm,beam,q,params,alpha);
            const R k=std::sqrt(e*e/4-project.beam_mass()*project.beam_mass());
            const R u=std::sqrt(e*e/4-project.mass()*project.mass());
            const R a[]={e/2,0,0,k},b[]={e/2,0,0,-k};
            const R c[]={e/2,u*std::sqrt(1-z*z),0,u*z},d[]={e/2,-c[1],0,-c[3]};
            project.set_momenta(a,b,c,d);
            it->second=project.result();
            for (unsigned i=0;i<16;++i) {
                spin h;
                for (unsigned j=0;j<4;++j) h[j]=i&(8>>j)?1:-1;
                it->second.amplitudes[i]=project.amp(h);
            }
#else
            it->second=evaluate_pair_gluon(sm,beam,q,params,alpha,e*e,z);
#endif
        }
        return it->second;
    }
};

void reference(const model& sm,const string& file,bool neutral=false) {
    sample test(sm,neutral);
    std::set<std::tuple<string,string,R,spin>> seen;
    read(file,[&](auto& row){
        string beam,q;
        spin h;
        R e,z,mu,B,I,J,V,W;
        row>>beam>>q>>e>>z>>mu>>h[0]>>h[1]>>h[2]>>h[3]>>B>>I>>J>>V>>W;
        check(row && seen.emplace(beam,q,e,h).second,"Invalid or duplicate signed reference");
        check(!neutral || (h[0]==-1 && h[1]==1),"Unphysical neutrino state");
        compare(mu,test.in.mz,mu,"Reference scale");
        const auto& x=test.get(beam,q,e,z,mu);
        const auto r=x.helicity(h);
        const R scale=std::sqrt(x.born);
        compare(r.born,B,scale,"Signed Born");
        compare(r.loop.single_pole,C(I,J),scale,"Signed IR");
        compare(r.loop.finite,C(V,W),scale,"Signed finite");
    });
    check(seen.size()==(neutral?144u:576u) && test.values.size()==36,"Incomplete signed set");
    std::cout<<seen.size()<<" signed single-color values. Maximum scaled error "<<worst<<'\n';
}

void legacy(const model& sm,const string& file) {
    unsigned n=0;
    read(file,[&](auto& row){
        string key;
        R m,e,z,mu,alpha,B,D,P,F,d,p,f;
        row>>key>>m>>e>>z>>mu>>alpha>>B>>D>>P>>F>>d>>p>>f;
        check(bool(row),"Bad legacy row");
        if (key!="eett") return;
        // This older benchmark used a massless electron, polar angle
        // relative to the positron, and different electroweak inputs.
        ew_inputs in;
        in.masses[6]=0;
        in.masses[0]=m;
        in.scale=mu;
        const auto x=evaluate_pair_gluon(sm,"e","t",in,alpha,e*e,-z);
        compare(x.born,B,B,"Legacy Born");
        compare(x.virt.double_pole,D,B,"Legacy double");
        compare(x.virt.single_pole,P,B,"Legacy IR");
        compare(x.virt.finite,F,B,"Legacy finite");
        ++n;
    });
    check(n==9,"Incomplete legacy samples");
    std::cout<<n<<" legacy MadLoop results. Maximum scaled error "<<worst<<'\n';
}

void madloop(const model& sm,const string& directory,const string& prefix,bool neutral=false) {
    sample test(sm,neutral);
    for (bool fixed:{false,true}) {
        std::set<std::tuple<string,string,R,int,spin>> seen;
        worst=0;
        R residual=0;
        read(directory+"/"+prefix+(fixed?"helicity.csv":"averaged.csv"),[&](auto& row){
            string beam,q;
            spin h{};
            R e,z,mu,B,I,J,V,W;
            row>>beam>>q>>e>>z>>mu;
            if (fixed) row>>h[0]>>h[1]>>h[2]>>h[3];
            row>>B>>I>>J>>V>>W;
            check(row && seen.emplace(beam,q,e,mu>1.5L*test.in.mz,h).second,"Bad MadLoop row");
            const auto& x=test.get(beam,q,e,z,mu);
            R b=0;
            C p{},f{};
            for (unsigned i=0;i<16;++i) {
                spin states;
                for (unsigned j=0;j<4;++j) states[j]=i&(8>>j)?1:-1;
                if (fixed && states!=h) continue;
                const auto a=x.helicity(states);
                const R w=((fixed || neutral)?3.L:.75L)*a.born;
                b+=w*a.born;
                p+=2*w*a.loop.single_pole;
                f+=2*w*a.loop.finite;
            }
            if (fixed) {
                check(!neutral || (h[0]==-1 && h[1]==1),"Unphysical neutrino spin");
                (void)x.helicity(h);
            }
            else {
                compare(b,x.born,x.born,"Born spin sum");
                compare(f.real(),x.virt.finite,x.born,"Finite spin sum");
            }
            compare(b,B,x.born,"MadLoop Born");
            compare(p,C(I,J),x.born,"MadLoop complex IR");
            if (prefix.empty() || prefix=="neutrino-") compare(f,C(V,W),x.born,"MadLoop complex finite");
            else {
                const R error=std::abs(f-C(V,W))/x.born;
                check(std::isfinite(error),"Nonfinite MadLoop diagnostic");
                residual=std::max(residual,error);
            }
        });
        check(seen.size()==72u*(fixed?(neutral?4u:16u):1u) && test.values.size()==72,"Missing MadLoop rows");
        std::cout<<seen.size()<<" MadLoop "<<(fixed?"polarized":"averaged");
        if (prefix.empty() || prefix=="neutrino-") std::cout<<" results. Maximum scaled error "<<worst<<'\n';
        else std::cout<<" "<<prefix<<"input diagnostic. Largest scaled finite residual "
                      <<residual<<'\n';
    }
}
} // namespace

int main(int argc,char** argv) try {
    check(argc>=2,"Pass model directory");
    const model sm(argv[1],1,"SM",4);
    if (argc==2) projection(sm);
    else if (argc==4 && string(argv[2])=="--reference") reference(sm,argv[3]);
    else if (argc==4 && string(argv[2])=="--reference-neutrino") reference(sm,argv[3],true);
    else if (argc==4 && string(argv[2])=="--madloop-neutrino") madloop(sm,argv[3],"neutrino-",true);
    else if (argc==4 && string(argv[2])=="--shell-neutrino") madloop(sm,argv[3],"neutrino-shell-",true);
    else if (argc==4 && string(argv[2])=="--native-neutrino") madloop(sm,argv[3],"neutrino-native-",true);
    else if (argc==4 && string(argv[2])=="--legacy") legacy(sm,argv[3]);
    else if (argc==4 && string(argv[2])=="--madloop") madloop(sm,argv[3],"");
    else if (argc==4 && string(argv[2])=="--shell") madloop(sm,argv[3],"shell-");
    else if (argc==4 && string(argv[2])=="--native") madloop(sm,argv[3],"native-");
    else throw std::invalid_argument("Expected models [--legacy CSV | --reference CSV | (--madloop|--native|--shell) DIRECTORY]. Append -neutrino to any option except --legacy for neutrino beams");
} catch (const std::exception& e) {
    std::cerr<<e.what()<<'\n';
    return 1;
}
