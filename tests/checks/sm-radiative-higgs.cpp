// Run with <model directory> <tests/checks/higgs-neutral-matched>.
#include "sm_radiative_higgs.hpp"
#ifdef CHECK_RADIATIVE_PROJECT
#include "radiative.hpp"
#endif
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <tuple>

using namespace hepcat::sm_loop;
using R=long double;
using C=std::complex<R>;
using std::string;

namespace {
void check(bool ok,const string& note) {
    if (!ok) throw std::runtime_error(note);
}
struct difference {
    R worst=0;
    void compare(C a,C b,R scale,const string& what) {
        const auto d=std::abs(a-b)/scale;
        if (!(d<2e-11L)) {
            std::cerr<<what<<" obtained "<<a<<" expected "<<b<<" scaled "<<d<<'\n';
            throw std::runtime_error(what);
        }
        worst=std::max(worst,d);
    }
};
template<class F> void each(const string& file,const string& title,F read) {
    std::ifstream input(file);
    string line;
    check(std::getline(input,line) && line==title,file);
    while (std::getline(input,line)) {
        std::replace(line.begin(),line.end(),',',' ');
        std::istringstream in(line);
        read(in);
        check(in && (in>>std::ws).eof(),line);
    }
    check(input.eof(),file);
}
}

int main(int argc,char** argv) try {
    check(argc==3,"Use models and the matched reference directory");
    const hepcat::model sm(argv[1],1,"SM",4);
    const auto p=model_higgs_inputs(sm);
    const string src=string(argv[2])+"/";
    std::map<string,decay_result> results;
    std::map<std::pair<string,string>,C> coefficients;
#ifdef CHECK_RADIATIVE_PROJECT
    std::map<string,radiative_project::decay> clients;
#endif
    difference direct,feynman,mg,sq;
    for (const string key:{"aa","za","gg"}) {
        const radiative_higgs x(sm,key);
        const auto r=x.evaluate(),other=higgs_decay(sm,p,key);
        const R scale=std::abs(r.equal_helicity);
        check(scale>0 && r.terms.size()==(key=="gg"?6:10),"Missing orientation or species");
        results.emplace(key,r);
        direct.compare(r.equal_helicity,other.equal_helicity,scale,key+" spin trace");
        direct.compare(r.width,other.width,r.width,key+" width");
        direct.compare(r.equal_helicity,x.evaluate(144).equal_helicity,scale,key+" refinement");
        for (const auto& [name,value]:r.terms) {
            coefficients.emplace(std::make_pair(key,name),value);
            const auto item=std::find_if(other.terms.begin(),other.terms.end(),
                [label=name](const auto& y){return y.first==label;});
            check(item!=other.terms.end(),"Missing direct spin trace");
            direct.compare(value,item->second,std::abs(value),key+" "+name);
        }
        coefficients.emplace(std::make_pair(key,"total"),r.form_factor);
        for (int i:{-2,0,2}) if (i || key=="za") for (int j:{-2,2}) {
            const auto text=x.amplitude(i,j).mathematica_compact();
            check((text.find("LoopSimplex")!=string::npos)==(i==j),"Incorrect symbolic helicity");
            if (i==j) check(text.find(i>0?"Angle":"Square")!=string::npos,"Bracket orientation");
        }
#ifdef CHECK_RADIATIVE_PROJECT
        auto& client=clients.try_emplace(key,sm,key).first->second;
        for (R z:{-1.L,-.37L,.44L,1.L}) for (R phi:{0.L,1.4L,4.4L}) {
            R sum=0;
            for (int h:{-2,2}) sum+=client.squared(h,h,z,phi);
            direct.compare(sum,r.squared,r.squared,key+" spin sum");
        }
#endif
    }
    each(src+"feynman.csv","channel,field,re,im",[&](auto& in) {
        string k,f; R r,i;
        check(bool(in>>k>>f>>r>>i),"Invalid Feynman field");
        const auto at=coefficients.find({k,f});
        check(at!=coefficients.end(),"Missing or duplicate Feynman coefficient");
        feynman.compare(at->second,{r,i},std::abs(C(r,i)),k+" "+f);
        coefficients.erase(at);
    });
    check(coefficients.empty(),"Incomplete Feynman comparison");
    std::set<std::tuple<string,R,R,int,int>> seen;
    each(src+"madloop.csv","channel,mu,cosine,h1,h2,re,im,square",[&](auto& in) {
        string k; int a,b; R mu,z,re,im,v;
        check(bool(in>>k>>mu>>z>>a>>b>>re>>im>>v),"Invalid MadLoop row");
        check((std::abs(mu-p.mw)<1e-10L || std::abs(mu-2*p.mw)<1e-10L) &&
              (z==1 || z==.6L) && (std::abs(a)==2 || (k=="za" && a==0)) &&
              std::abs(b)==2 && seen.emplace(k,mu,z,a,b).second,"Invalid or duplicate spin");
        const auto& r=results.at(k);
#ifdef CHECK_RADIATIVE_PROJECT
        const auto u=clients.at(k).amp(a,b,z);
        const auto w=clients.at(k).squared(a,b,z);
#else
        const auto u=a==b?r.equal_helicity:C{};
        const auto w=(k=="gg"?8:1)*std::norm(u);
#endif
        mg.compare(u,{re,im},std::abs(r.equal_helicity),k+" complex");
        sq.compare(w,v,r.squared/2,k+" square");
    });
    check(seen.size()==56,"Incomplete MadLoop comparison");
    std::cout<<"Direct spin trace and quadrature "<<direct.worst
             <<", 29 signed Feynman coefficients "<<feynman.worst
             <<", 56 MadLoop spins "<<mg.worst<<", squares "<<sq.worst<<'\n';
} catch (const std::exception& e) {std::cerr<<e.what()<<'\n';return 1;}
