// Build target test_sm_ew_current. Supply models and tests/checks.
// All amplitudes are sewn before reading any independent reference values.
#include "sm_ew_current.hpp"
#include "model.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>

using namespace hepcat;
using namespace hepcat::sm_loop;
using R=long double;
using row=std::array<R,4>;

namespace {
R biggest_uv=0;
void check(bool pass,const std::string& message) {
    if (!pass) throw std::runtime_error(message);
}
void uv(const ct_value& x) {
    check(std::abs(x.uv)<2.e-13L,"Uncanceled weak UV pole");
    biggest_uv=std::max(biggest_uv,std::abs(x.uv));
}
row chiral(const neutral_result::end& x,R weight) {
    const auto g=std::conj(x.weak.tree);
    return {weight*std::norm(g),2*weight*std::real(g*x.photon_double),
            2*weight*std::real(g*x.photon_single),
            2*weight*std::real(g*(x.weak.finite+x.photon_finite))};
}
void compare(row values,row expected,row& errors,const std::string& process) {
    for (unsigned i=0;i<4;++i) {
        const auto diff=std::abs(values[i]-expected[i]);
        if (!(diff<=2.e-10L*std::max(1.L,std::abs(expected[i])))) {
            std::cerr<<process<<" column "<<i<<" got "<<std::setprecision(16)
                     <<values[i]<<" expected "<<expected[i]<<'\n';
            throw std::runtime_error("Weak current disagreement");
        }
        errors[i]=std::max(errors[i],diff);
    }
}
template<class Calculation>
void scan(const std::string& path,unsigned channels,const Calculation& calc) {
    std::ifstream input(path);
    std::string text;
    check(bool(std::getline(input,text)),"Missing file "+path);
    row errors{};
    std::map<std::string,std::set<std::array<R,6>>> seen;
    while (std::getline(input,text)) {
        std::replace(text.begin(),text.end(),',',' ');
        std::istringstream line(text);
        ew_inputs in; in.masses.fill(0);
        std::string channel,extra;
        row ref;
        check(bool(line>>channel>>in.mz>>in.mw>>in.mh>>in.masses[0]>>in.scale>>in.alpha
                       >>ref[0]>>ref[1]>>ref[2]>>ref[3]) && !(line>>extra),"Invalid row "+text);
        check(seen[channel].insert({in.mz,in.mw,in.mh,in.masses[0],in.scale,in.alpha}).second,
              "Duplicate input point "+text);
        compare(calc(channel,in),ref,errors,text);
    }
    check(seen.size()==channels,"Missing channel in "+path);
    for (auto& [field,points]:seen) check(points.size()==5,"Incomplete scan for "+field);
    std::cout<<path<<" ("<<5*channels<<" rows), max absolute differences";
    for (auto x:errors) std::cout<<' '<<x;
    std::cout<<'\n';
}
}
int main(int argc,char** argv) try {
    check(argc==3,"Supply models and tests/checks");
    const model sm(argv[1],1,"SM",4);
    const std::string root=argv[2];
    std::map<std::string,neutral_formula> z;
    std::map<std::string,charged_formula> w,conjugate;
    for (const auto& name:{"ne","e","u","d","b","nm","nl","m","l","c","s"})
        z.emplace(name,sew_neutral_current(sm,name));
    for (const auto& pair:{std::pair{"ne","e"},{"u","d"},{"nm","m"},{"nl","l"},{"c","s"}}) {
        w.emplace(pair.first,sew_charged_current(sm,pair.first,pair.second,"W-"));
        conjugate.emplace(pair.first,sew_charged_current(sm,pair.second,pair.first,"W+"));
    }
    check(z.at("b").left.vertex.mathematica().find("LoopC0")!=std::string::npos &&
          z.at("b").left.vertex.latex().find("Mt")!=std::string::npos &&
          w.at("ne").counterterm.plain_text().find("DeltaWW")!=std::string::npos,
          "Lost a symbolic master, partner mass or field shift");
    auto evaluate=[&](const std::string& name,ew_inputs in) {
        const auto n=evaluate_neutral_current(z.at(name),sm,in);
        uv(n.left.weak); uv(n.right.weak);
        check(std::abs(n.left.weak.ir)+std::abs(n.right.weak.ir)<1.e-13L,"IR pole in weak part");
        return n;
    };
    scan(root+"/neutral-madloop/virtual.csv",5,[&](const std::string& name,ew_inputs in){
        const auto n=evaluate(name,in);
        return row{n.born,n.double_pole,n.single_pole,n.finite};
    });
    scan(root+"/neutral-madloop/chiral.csv",10,[&](const std::string& name,ew_inputs in){
        const auto field=name.substr(0,name.size()-1);
        const auto n=evaluate(field,in);
        check(name.back()=='L' || name.back()=='R',"Missing chirality");
        return chiral(name.back()=='L'?n.left:n.right,2*in.mz*in.mz*sm.particle(field).color/3);
    });
    row checks{};
    auto charged=[&](const std::string& name,ew_inputs in){
        auto get=[&](const charged_formula& f){
            auto x=evaluate_charged_current(f,sm,in);
            uv(x.left);
            return row{x.born,x.double_pole,x.single_pole,x.finite};
        };
        auto value=get(w.at(name));
        compare(value,get(conjugate.at(name)),checks,"Charge conjugation "+name);
        return value;
    };
    scan(root+"/charged-madloop/virtual.csv",2,charged);
    ew_inputs in; in.masses.fill(0); in.masses[0]=173;
    for (const auto& p:{std::pair{"ne","nm"},{"ne","nl"},{"u","c"}})
        compare(charged(p.first,in),charged(p.second,in),checks,"W generation");
    for (const auto& p:{std::pair{"ne","nm"},{"ne","nl"},{"e","m"},{"e","l"},{"u","c"},{"d","s"}}) {
        const auto a=evaluate(p.first,in),b=evaluate(p.second,in);
        compare({a.born,a.double_pole,a.single_pole,a.finite},
                {b.born,b.double_pole,b.single_pole,b.finite},checks,"Z generation");
    }
    for (const auto& name:{"ne","e","b","u"}) {
        auto alt=in; alt.scale*=2;
        check(std::abs(evaluate(name,in).inclusive_width-evaluate(name,alt).inclusive_width)<1.e-12L,
              "Scale-dependent inclusive width");
    }
    unsigned rejected=0;
    try { evaluate_neutral_current(z.at("b"),sm,{}); } catch(const std::invalid_argument&) { ++rejected; }
    try { evaluate_charged_current(w.at("ne"),sm,{}); } catch(const std::invalid_argument&) { ++rejected; }
    check(rejected==2,"Silently dropped an external mass");
    std::cout<<"Maximum residual UV coefficient "<<biggest_uv<<'\n';
    return 0;
} catch(const std::exception& e) { std::cerr<<e.what()<<'\n'; return 1; }
