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
R biggest_uv=0, biggest_ir=0, biggest_integral=0;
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
template<class T>
void inclusive(const T& x,R mass) {
    biggest_ir=std::max({biggest_ir,std::abs(x.double_pole+x.real.double_pole),
                         std::abs(x.single_pole+x.real.single_pole)});
    check(std::abs(x.double_pole+x.real.double_pole)<1.e-11L &&
          std::abs(x.single_pole+x.real.single_pole)<1.e-11L,"Uncanceled real photon poles");
    check(std::abs(x.inclusive_width*16*std::acos(-1.L)*mass-x.born-x.finite-x.real.finite)
          <1.e-10L,"Inconsistent inclusive width");
}

// Integrate the massless radiator in noninteger dimension *before*
// expanding. Use the first six values at eps<0 to extrapolate the
// finite part independently of the expanded coefficients.
template<class T>
void finite_moment(const T& x,R q,R r,R mu,R mass,R alpha) {
    auto beta=[](R a,R b){return std::tgamma(a)*std::tgamma(b)/std::tgamma(a+b);};
    std::array<R,6> z;
    const R pref=x.born*alpha/(2*std::acos(-1.L));
    for (int i=0;i<6;++i) {
        const R h=.0625L/(1u<<i);
        // r = x+y and t=x/r. Expand only the charge polynomial
        // in t and 1-t, then integrate both variables exactly.
        R moment=0;
        for (int j=0;j<3;++j) {
            const R c=j==0?q*q:j==1?2*q*r:r*r;
            moment+=c*(2*beta(2*h,2+h)*beta(h+j,h+(2-j))
                +(1+h)*beta(2+2*h,1+h)*(beta(h+(j+2),h+(2-j))+beta(h+j,h+(4-j))));
        }
        z[i]=pref*std::pow(mass/mu,2*h)*moment-x.real.double_pole/(h*h)+x.real.single_pole/h;
    }
    for (int j=1;j<6;++j) for (int i=0;i<6-j;++i)
        z[i]=z[i+1]+(z[i+1]-z[i])/((1u<<j)-1);
    biggest_integral=std::max(biggest_integral,std::abs(z[0]-x.real.finite));
    check(std::abs(z[0]-x.real.finite)<2.e-7L,"Independent real integral");
}

void real_scan(const model& sm,const std::string& path) {
    std::map<std::string,radiative_formula> radiator;
    radiator.emplace("ne",sew_radiative_current(sm,"ne","e","W-"));
    radiator.emplace("u",sew_radiative_current(sm,"u","d","W-"));
    radiator.emplace("e",sew_radiative_current(sm,"e","e","Z"));
    std::ifstream input(path);
    std::string text;
    check(bool(std::getline(input,text)),"Missing photon table");
    std::map<std::string,unsigned> counts;
    check(radiator.at("u").square.latex().find("s_{13}")!=std::string::npos &&
          radiator.at("ne").finite.plain_text().find("log(")!=std::string::npos &&
          radiator.at("e").single_pole.mathematica().find("mu2")!=std::string::npos,
          "Unexpected radiation formula export");
    R worst=0,zero=0;
    unsigned zeros=0;
    while (std::getline(input,text)) {
        std::replace(text.begin(),text.end(),',',' ');
        std::istringstream line(text);
        ew_inputs in; in.masses.fill(0); in.masses[0]=173;
        std::string channel;
        R x,y,ref;
        check(bool(line>>channel>>in.mz>>in.mw>>in.alpha>>x>>y>>ref),"Bad photon point");
        const auto value=radiative_square(radiator.at(channel),sm,in,x,y);
        if (channel=="u" && x==2*y) {
            check(value<1.e-25L && ref<1.e-25L,"Radiation zero lost");
            zero=std::max(zero,std::abs(value-ref));
            ++zeros;
        } else {
            check(ref>0 && std::abs(value/ref-1)<1.e-8L,"MadGraph photon disagreement "+text);
            worst=std::max(worst,std::abs(value/ref-1));
        }
        ++counts[channel];
    }
    check(counts["u"]==12 && counts["ne"]==12 && counts["e"]==12 && zeros==2,"Photon coverage");
    std::cout<<"Photon emission, max relative difference "<<worst
             <<", absolute at two radiation zeros "<<zero<<'\n';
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
    real_scan(sm,root+"/radiative-madgraph/real.csv");
    auto evaluate=[&](const std::string& name,ew_inputs in) {
        const auto n=evaluate_neutral_current(z.at(name),sm,in);
        inclusive(n,in.mz);
        if (name=="e") finite_moment(n,-1,-1,in.scale,in.mz,in.alpha);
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
            inclusive(x,in.mw);
            if (name=="ne") finite_moment(x,0,-1,in.scale,in.mw,in.alpha);
            if (name=="u") finite_moment(x,2.L/3,-1.L/3,in.scale,in.mw,in.alpha);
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
    for (auto name:{"ne","u"}) {
        auto alt=in; alt.scale*=3;
        check(std::abs(evaluate_charged_current(w.at(name),sm,in).inclusive_width-
                       evaluate_charged_current(w.at(name),sm,alt).inclusive_width)<1.e-12L,
              "Scale-dependent charged width");
    }
    unsigned rejected=0;
    try { evaluate_neutral_current(z.at("b"),sm,{}); } catch(const std::invalid_argument&) { ++rejected; }
    try { evaluate_charged_current(w.at("ne"),sm,{}); } catch(const std::invalid_argument&) { ++rejected; }
    check(rejected==2,"Silently dropped an external mass");
    std::cout<<"Maximum residual UV coefficient "<<biggest_uv<<'\n';
    std::cout<<"Maximum IR residue "<<biggest_ir<<", extrapolated phase space error "<<biggest_integral<<'\n';
    return 0;
} catch(const std::exception& e) { std::cerr<<e.what()<<'\n'; return 1; }
