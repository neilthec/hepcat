// test_sm_neutral_pair models [--reference CSV | --madloop DIRECTORY]
#ifdef CHECK_SPINAS_NEUTRAL_PAIR
#include "neutral_pair.hpp"
#endif
#include "sm_neutral_pair.hpp"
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
#include <vector>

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
        std::cerr.precision(18);
        std::cerr<<what<<" computed "<<actual<<" expected "<<expected<<" scaled "<<error<<'\n';
        throw std::runtime_error(what);
    }
    worst=std::max(error,worst);
}
std::vector<std::pair<string,string>> channels() {
    std::vector<std::pair<string,string>> result;
    for (string b:{"ne","nm","nl"}) {
        for (string q:{"u","d","c","s","t","b","e","m","l"})
            if (b!="n"+q) result.emplace_back(b,q);
    }
    result.emplace_back("ne","nm");
    result.emplace_back("ne","nl");
    result.emplace_back("nm","nl");
    return result;
}

neutral_pair_result point(const model& sm,const string& beam,const string& field,
                          ew_inputs in,R E,R z) {
#ifdef CHECK_SPINAS_NEUTRAL_PAIR
    neutral_pair_project::process p(sm,beam,field,in);
    const ldouble e=E/2,v=std::sqrt(e*e-p.mass()*p.mass()),x=v*std::sqrt(1-z*z);
    const ldouble a[]{e,0,0,e},b[]{e,0,0,-e},q[]{e,x,0,v*z},r[]{e,-x,0,-v*z};
    p.set_momenta(a,b,q,r);
    return p.result();
#else
    return neutral_pair(sm,beam,field,in).evaluate(E*E,z);
#endif
}

void projection(const model& sm) {
    const auto in=model_ew_inputs(sm);
    auto high=in;
    high.scale*=2;
    const auto params=validation::model_parameters(sm);
    unsigned total=0;
    const R s=250000,z=.4L;
    for (const auto& [beam,f]:channels()) {
        const string label=beam+" "+f;
        const auto& g=sm.particle(f);
        const R m=g.mass=="0"?0:params.at(g.mass).real();
        const auto event=point(sm,beam,f,in,500,z);
        const auto changed=point(sm,beam,f,high,500,z);
        check(event.born>0,label+" positive Born");
        const R norm=std::sqrt(event.born);
        C soft{};
        if (m>0) {
            const R beta=std::sqrt(1-4*m*m/s),Q=g.color==1?-1.L:(f=="u" || f=="c" || f=="t"?2.L:-1.L)/3;
            soft=in.alpha*Q*Q/(4*pi)*((1+beta*beta)/beta*C(2*std::acosh(250/m),-pi)-2.L);
        }
        for (unsigned i=0;i<16;++i) {
            spin h;
            for (unsigned j=0;j<4;++j) h[j]=i&(8>>j)?1:-1;
            const auto a=event.helicity(h);
            if (i/4!=1 || (m==0 && i%4!=1)) {
                check(a.born==0 && a.loop.finite==C{} && a.loop.ir==C{},label+" inactive chirality");
                continue;
            }
            const auto formula=sew_neutral_pair(sm,beam,f,h);
            auto replay=[&](const amp_expression& x){return evaluate_pair_nlo_expression(x,sm,in,s,z);};
            const auto v=replay(formula.loop);
            compare(replay(formula.born).finite,a.born,norm,label+" tree");
            compare(replay(formula.photonic).finite,a.photonic.finite,norm,label+" photon");
            compare(v.finite,a.loop.finite,norm,label+" finite");
            compare(v.ir,a.loop.ir,norm,label+" IR");
            compare(v.uv,0,norm,label+" symbolic UV");
            compare(a.loop.uv,0,norm,label+" UV");
            compare(a.weak.ir,0,norm,label+" weak IR");
            compare(a.loop.ir,soft*a.born,norm,label+" complex soft factor");
            compare(changed.helicity(h).loop.finite,a.loop.finite+std::log(4.L)*a.loop.ir,norm,label+" scale");
            ++total;
        }
    }
    check(total==99,"Incomplete physical spin set");
    for (string f:{"nm","m"}) {
        const weak_pair kernel(sm,"ne",f,in);
        const auto event=kernel.evaluate(s,z);
        const auto& closed=kernel.closed();
        const R v=std::sqrt(1-4*kernel.kinematics(s).m*kernel.kinematics(s).m/s);
        const R t=1/std::sqrt(3.L);
        const R rate=v*(closed.evaluate(s,t).born+closed.evaluate(s,-t).born)/(32*pi*s);
        compare(closed.born_rate(s),rate,rate,"Chiral Born normalization");
        for (spin h:std::array<spin,3>{{{1,-1,-1,1},{1,1,-1,-1},{-1,1,1,-1}}}) {
            if (f=="m" && h[0]==-1) continue;
            const auto& x=event.helicity(h);
            check(x.born==0 && x.loop.uv==C{} && x.loop.finite==C{} &&
                  x.fermion_vertex.finite==C{} && x.boson_vertex.finite==C{} &&
                  x.boxes.finite==C{} && x.closed.finite==C{},"Padded weak state");
            const auto y=sew_neutral_pair(sm,"ne",f,h);
            check(y.loop.plain_text()=="0" && y.born.plain_text()=="0","Symbolic padded state");
        }
    }
    auto reject=[](auto run) {
        try {run();} catch (const std::invalid_argument&) {return;}
        throw std::runtime_error("Invalid input accepted");
    };
    reject([&]{neutral_pair(sm,"e","u",in);});
    reject([&]{neutral_pair(sm,"ne","ne",in);});
    reject([&]{neutral_pair(sm,"ne","e",in);});
    reject([&]{sew_neutral_pair(sm,"nl","l",{-1,1,-1,1});});
    reject([&]{sew_neutral_pair(sm,"ne","t",{-1,0,-1,1});});
    reject([&]{neutral_pair(sm,"nm","b",in).evaluate(in.mz*in.mz,.1L);});
    reject([&]{neutral_pair(sm,"nm","t",in).evaluate(90000,.1L);});
    std::cout<<"27 channels and 99 physical helicities, two scales";
}

struct grid {
    const model& sm;
    using key=std::tuple<string,string,R,R,R>;
    std::map<key,neutral_pair_result> cache;
    std::set<std::pair<key,spin>> seen;
    void read(const string& path,bool madloop,bool averaged=false) {
        std::ifstream input(path);
        string line;
        check(bool(std::getline(input,line)),"Missing file "+path);
        unsigned n=0;
        while (std::getline(input,line)) {
            ++n;
            std::replace(line.begin(),line.end(),',',' ');
            std::istringstream row(line);
            try {
                string b,f,tail;
                R E,z,mu,born,x,y,u,v;
                spin h{};
                row>>b>>f>>E>>z>>mu;
                if (!averaged) for (auto& sign:h) row>>sign;
                row>>born>>x>>y>>u>>v;
                check(row && !(row>>tail),"Wrong column count");
                if (!averaged) {
                    check(h[0]==-1 && h[1]==1,"Inactive incident chirality");
                    if (sm.particle(f).mass=="0")
                        check(h[2]==-1 && h[3]==1,"Inactive final chirality");
                }
                const auto k=key{b,f,E,z,mu};
                check(seen.emplace(k,h).second,"Repeated record");
                auto [it,fresh]=cache.try_emplace(k);
                if (fresh) {
                    auto in=model_ew_inputs(sm);
                    in.scale=mu;
                    it->second=point(sm,b,f,in,E,z);
                }
                const auto& pt=it->second;
                const auto a=averaged?neutral_pair_result::spin{}:pt.helicity(h);
                const R weight=madloop?sm.particle(f).color*a.born:1;
                const auto value=averaged?pt.virt:madloop?(2*weight)*a.loop:a.loop;
                const R tree=averaged?pt.born:weight*a.born;
                const R norm=madloop?pt.born:std::sqrt(pt.born);
                compare(tree,born,norm,"Born");
                compare(value.ir,{x,y},norm,"IR");
                compare(value.finite,{u,v},norm,"Finite");
                compare(value.uv,0,norm,"UV");
            } catch (const std::exception& error) {
                throw std::runtime_error(path+" row "+std::to_string(n+1)+" "+line+" "+error.what());
            }
        }
        check(n==(averaged?108:396) && cache.size()==108,"Incomplete comparison grid");
        for (const auto& [beam,f]:channels()) {
            std::set<std::pair<int,int>> points;
            const R nominal=model_ew_inputs(sm).scale;
            for (const auto& [k,e]:cache) {
                const auto& [b,field,E,z,mu]=k;
                if (beam!=b || f!=field) continue;
                check((E==500 && std::abs(z-.4L)<1.e-15L) ||
                      (E==800 && std::abs(z+.27L)<1.e-15L),"Incorrect energy or angle");
                const int scale=std::lround(mu/nominal);
                check((scale==1 || scale==2) && std::abs(mu/nominal-scale)<1.e-14L,"Incorrect scale");
                points.emplace(int(E),scale);
            }
            check(points.size()==4,"Missing kinematics for "+beam+" "+f);
        }
        std::cout<<path<<" "<<n<<" records. ";
    }
};
} // namespace

int main(int argc,char** argv) try {
    check(argc>=2,"Pass model directory");
    const model sm(argv[1],1,"SM",4);
    grid test{sm};
    if (argc==2) projection(sm);
    else if (argc==4 && string(argv[2])=="--reference") test.read(argv[3],false);
    else if (argc==4 && string(argv[2])=="--madloop") {
        test.read(string(argv[3])+"/helicity.csv",true);
        test.read(string(argv[3])+"/averaged.csv",true,true);
    } else throw std::invalid_argument("Expected models [--reference CSV | --madloop DIRECTORY]");
    std::cout<<" maximum scaled discrepancy "<<worst<<'\n';
} catch (const std::exception& e) {
    std::cerr<<e.what()<<'\n';
    return 1;
}
