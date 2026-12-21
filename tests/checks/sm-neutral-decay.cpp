#include "model.hpp"
#include "sm_neutral_decay_spinas.hpp"
#ifdef CHECK_SPINAS_DECAY
#include "neutral.hpp"
#endif
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <tuple>

namespace {
using namespace hepcat::sm_loop;
using R=long double;
using C=std::complex<R>;
using hepcat::model;
using point=std::tuple<std::string,int>;
R worst=0;

void require(bool ok,const std::string& label) {
    if (!ok) throw std::runtime_error(label);
}
void check(C v,C ref,const std::string& label,R scale=1,R tol=2.e-12L) {
    const R e=std::abs(v-ref)/scale;
    if (!(e<tol)) {
        std::cerr<<label<<"    "<<v<<" vs "<<ref<<" scaled "<<e<<'\n';
        throw std::runtime_error("Neutral decay disagreement");
    }
    worst=std::max(worst,e);
}
template<class F>
void rows(const std::string& file,unsigned count,const F& read) {
    std::ifstream in(file);
    std::string line;
    require(bool(std::getline(in,line)),"Missing "+file);
    unsigned n=0;
    while (std::getline(in,line)) {
        std::replace(line.begin(),line.end(),',',' ');
        std::istringstream r(line);
        read(r);
        std::string extra;
        require(bool(r) && !(r>>extra),"Malformed row "+line);
        ++n;
    }
    require(n==count,"Incomplete "+file);
}
void parameter(R v,R ref,const std::string& label) {
    require(std::isfinite(v) && std::abs(v-ref)<2.e-13L*std::abs(ref),"Wrong "+label);
}
int scale(const ew_inputs& in,R mu) {
    const int n=mu>1.5L*in.mz?2:1;
    parameter(mu,n*in.mz,"scale");
    return n;
}
R mass(const ew_inputs& in,const std::string& f) {
    return in.masses.at(std::map<std::string,int>{{"ne",6},{"nm",7},{"nl",8}}.at(f));
}
void decays(const model& sm,const std::string& root) {
    const auto in=model_ew_inputs(sm);
    std::map<point,neutral_result> values;
#ifdef CHECK_SPINAS_DECAY
    std::map<point,neutral_project::decay> code;
#endif
    for (const auto& f:neutral_daughters(sm)) for (int n:{1,2}) {
        const auto formula=sew_neutral_decay(sm,f);
        require(formula.loop.str().find("SpinorChain")!=std::string::npos &&
                formula.loop.latex().find("C_0")!=std::string::npos &&
                formula.loop.mathematica().find("LoopC0")!=std::string::npos,"Lost chiral structure");
        auto p=in;
        p.scale*=n;
        const auto x=evaluate_neutral_current(formula.current,sm,p);
        values.emplace(point{f,n},x);
        check(x.left.weak.ir,{},"neutral IR");
        check(x.real.finite,{},"neutral radiation");
        check(x.right.weak.finite,{},"right handed");
        check(x.born+x.finite,16*std::acos(-1.L)*p.mz*x.inclusive_width,"phase space",x.born);
#ifdef CHECK_SPINAS_DECAY
        code.emplace(point{f,n},neutral_project::decay(sm,f,p.scale));
#endif
    }
    require(values.size()==6,"Missing neutrino species");
    worst=0;
    std::set<point> seen;
    rows(root+"/neutral-massive-reference/reference.csv",6,[&](auto& r) {
        std::string f;
        R m,z,mu,B,u,v,w,cu,cv,pole,re,im;
        r>>f>>m>>z>>mu>>B>>u>>v>>w>>cu>>cv>>pole>>re>>im;
        const point key{f,scale(in,mu)};
        require(seen.insert(key).second,"Repeated reference");
        parameter(z,in.mz,"Z mass");
        parameter(m,mass(in,f),"charged partner");
        const auto x=values.at(key).left.weak;
        check(x.tree,B,"signed tree");
        check(x.uv,pole*B,"signed UV");
        check(x.finite,C(re,im)*B,"signed loop");
        auto input=in;
        input.scale=mu;
        auto form=sew_neutral_current(sm,f);
        form.left.counterterm=hepcat::amp_expression("0",{"0","0","MZ"});
        const auto vertex=evaluate_neutral_current(form,sm,input).left.weak;
        check(vertex.uv,u*B,"proper UV");
        check(vertex.finite,C(v,w)*B,"proper finite");
        check(x.uv-vertex.uv,cu*B,"shift UV");
        check(x.finite-vertex.finite,cv*B,"shift finite");
    });
    bool rejected=false;
    try { (void)sew_neutral_decay(sm,"e"); } catch(const std::invalid_argument&) { rejected=true; }
    require(rejected,"Charged fermions need the full massive current");
    std::cout<<"Six signed vertex, on-shell shift and sum comparisons. Maximum "<<worst<<'\n';
    worst=0;
    for (bool spin:{true,false}) {
        std::set<std::tuple<point,R,int,int,int>> keys;
        rows(root+"/neutral-massive-madloop/"+(spin?"helicity":"averaged")+".csv",spin?144:12,[&](auto& r) {
            std::string f;
            R m,z,mu,c,b,d,p,v,cu,cv,u,t,y,w;
            int h=0,i=0,j=0;
            r>>f>>m>>z>>mu>>c;
            if (spin) r>>h>>i>>j;
            r>>b>>d>>p>>v>>cu>>cv>>u>>t>>y>>w;
            const point key{f,scale(in,mu)};
            const auto& a=values.at(key);
            require((c==.6L || c==-.27L) && keys.emplace(key,c,h,i,j).second,"Bad decay point");
            parameter(m,mass(in,f),"charged mass");
            parameter(z,in.mz,"parent mass");
            check(d,0,"double pole",a.born);
            check(p+cu,u,"counterterm pole",a.born);
            check(v+cv,t,"counterterm finite",a.born);
            const auto& g=a.left.weak;
            R B=a.born;
            C V=2.L*B*g.finite/g.tree,P=2.L*B*g.uv/g.tree;
            if (spin) {
                require((h==0 || std::abs(h)==2) && std::abs(i)==1 && std::abs(j)==1,"Bad spin");
#ifdef CHECK_SPINAS_DECAY
                const auto x=code.at(key).amp(h,i,j,c);
                B=std::norm(x.tree);
                V=2.L*std::conj(x.tree)*x.finite;
                P=2.L*std::conj(x.tree)*x.uv;
                check(std::norm(code.at(key).amp(h,i,j,c,.79L).tree),B,"azimuth",a.born);
#else
                const R weight=i==-1 && j==1 ?
                    (h==0?1.5L*(1-c*c):.75L*std::pow(1-h*c/2,2)):0;
                B*=weight; V*=weight; P*=weight;
#endif
            }
            check(B,b,"Born",a.born);
            check(P,C(u,w),"single pole",a.born);
            check(V,C(t,y),"complex interference",a.born);
        });
    }
    std::cout<<"144 fixed spins and 12 averages. Maximum / averaged Born "<<worst<<'\n';
}

void zeros(const model& sm,const std::string& root) {
    const auto in=model_ew_inputs(sm);
    const std::map<std::string,std::string> channels{{"ne","ne"},{"nm","nm"},{"nl","nl"},{"aa","A"},{"gg","G"}};
    for (const auto& [_,f]:channels) {
        const bool h=f.size()>1;
        const std::string parent=h?"h":"Z",second=h?sm.antiparticle(f):f;
        const auto sel=select_decay(sm,parent,f,second);
        require(sel.zero && sel.zero->str()=="0","Missing selection proof");
#ifdef CHECK_SPINAS_DECAY
        const auto a=neutral_project::excluded(sm,parent,f,second);
        require(a.uv==C{} && a.finite==C{} && a.ir==C{},"Generated zero failed");
#endif
    }
    R amp=0,square=0;
    for (bool spin:{true,false}) {
        std::set<std::tuple<std::string,int,R,int,int,int,int>> seen;
        rows(root+"/neutral-decay-zero-madloop/"+(spin?"helicity":"averaged")+".csv",spin?288:40,[&](auto& r){
            std::string f;
            int mode,h=0,i=0,j=0;
            R m,mu,c,x,y,z;
            r>>f>>m>>mu>>c>>mode;
            const bool scalar=channels.at(f).size()>1;
            parameter(m,scalar?in.mh:in.mz,"null test mass");
            if (spin) {
                r>>h>>i>>j;
                require((scalar?h==0:h==0 || std::abs(h)==2) &&
                        std::abs(i)==(scalar?1:2) && std::abs(j)==std::abs(i),"Bad null spin");
                for (int k=0;k<3;++k) {
                    R a=0,b=0;
                    r>>a>>b;
                    const R v=std::abs(C(a,b));
                    require(v<1.e-13L,"Nonzero complex coefficient in null check");
                    amp=std::max(amp,v);
                }
            }
            r>>x>>y>>z;
            for (auto v:{x,y,z}) {
                require(std::abs(v)<1.e-26L,"Nonzero MadLoop square in null check");
                square=std::max(square,std::abs(v));
            }
            require((mode==4 || mode==5) && (c==.6L || c==-.27L) &&
                seen.emplace(f,scale(in,mu),c,mode,h,i,j).second,"Repeated or invalid null test");
        });
    }
    std::cout<<"Five exact zeros, 288 MadLoop spins and 40 averages. Maximum absolute amplitude "
             <<amp<<" GeV, square "<<square<<" GeV^2\n";
}
}
int main(int argc,char** argv) try {
    require(argc==3,"Supply models and tests/checks");
    const model sm(argv[1],1,"SM",4);
    std::cout<<std::setprecision(12);
    decays(sm,argv[2]);
    zeros(sm,argv[2]);
} catch (const std::exception& e) {
    std::cerr<<e.what()<<'\n';
    return 1;
}
