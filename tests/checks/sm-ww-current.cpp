// Run once against the native API and again inside its generated SPINAS project.
#include "sm_ww_current.hpp"
#include "model.hpp"
#ifdef CHECK_WW_SPINAS
#include "ww.hpp"
#endif
#include <algorithm>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <tuple>

namespace {
using namespace hepcat;
using namespace hepcat::sm_loop;
using R=long double;
using C=ct_value::number;
using event=std::tuple<char,int,R>;
using terms=ww_current_terms<ct_value>;
const std::map<std::string,ww_vertex<ct_value> terms::*> members{
    {"fermion",&terms::fermion},{"charged",&terms::charged},{"neutral",&terms::neutral},
    {"scalar",&terms::scalar},{"photon",&terms::photon},{"self",&terms::partner}
};
void require(bool ok,const std::string& note) {if (!ok) throw std::runtime_error(note);}
struct errors {
    R max{};
    void compare(C x,C y,const std::string& context,R unit=1,R tol=5.e-11L) {
        const R d=std::abs(x-y)/unit;
        if (!(unit>0 && d<tol)) {
            std::ostringstream line;
            line<<std::setprecision(17)<<context<<" got "<<x<<" expected "<<y<<" difference "<<d;
            throw std::runtime_error(line.str());
        }
        max=std::max(max,d);
    }
    void check(ct_value x,ct_value y,const std::string& label) {
        compare(x.uv,y.uv,label+" UV");
        compare(x.ir,y.ir,label+" IR");
        compare(x.finite,y.finite,label+" finite");
    }
};
template<class F> void rows(const std::string& name,bool mad,bool fixed,F read) {
    std::ifstream input(name);
    std::string line;
    require(bool(std::getline(input,line)),"Missing table "+name);
    std::set<std::tuple<std::string,event,ww_spins>> seen;
    while (std::getline(input,line)) {
        std::replace(line.begin(),line.end(),',',' ');
        std::istringstream row(line);
        std::string channel;
        if (mad) row>>channel;
        char b;
        R E,z;
        row>>b>>E>>z;
        ww_spins h{};
        if (fixed) for (int& x:h) row>>x;
        require(row && (b=='e' || b=='x') && (E==400 || E==500 || E==750) &&
                (z==-.64L || z==.3L || z==.79L),"Invalid event "+line);
        const event key{b,int(E),z};
        require(seen.emplace(channel,key,h).second,"Duplicate comparison "+line);
        std::vector<R> values;
        R x;
        while (row>>x) values.push_back(x);
        require(row.eof() && values.size()==(mad?5:43),"Incomplete comparison "+line);
#ifdef CHECK_WW_SPINAS
        if (b!='e') continue;
#endif
        read(key,h,channel,values,line.substr(0,52));
    }
    require(seen.size()==18*(fixed?36:1)*(mad?members.size():1),"Missing comparisons "+name);
}
using grid=std::map<event,ww_current_result>;
void references(const grid& data,const std::string& root) {
    errors tree,full,dual,total,projected,averages;
    rows(root+"/ew-ww-current-reference/reference.csv",false,true,
         [&](event key,ww_spins h,const auto&,const auto& values,const auto& text) {
        const auto spin=data.at(key).helicity(h);
        unsigned i=0;
        tree.compare(spin.born,values.at(i++),text);
        auto next=[&](bool soft) {
            const R pole=values.at(i++),re=values.at(i++),im=values.at(i++);
            const R ir=soft?values.at(i++):0;
            return ct_value{{},pole,ir,C(re,im)};
        };
        ct_value sum;
        for (std::string channel:{"fermion","charged","neutral","scalar","self","photon"}) {
            const auto& part=spin.*members.at(channel);
            dual.check(part.projected,next(channel=="photon"),"dual "+channel+" "+text);
            const auto expected=next(channel=="photon");
            full.check(part.full,expected,"full "+channel+" "+text);
            sum=sum+expected;
        }
        const auto shift=next(true);
        full.check(spin.shifts,shift,"shifts "+text);
        total.check(spin.loop,sum+shift,"sum "+text);
        require(i==values.size(),"Reference column mismatch");
    });
    std::cout<<data.size()*36<<" signed Feynman cases. Maximum absolute differences, Born "<<tree.max
             <<", dual "<<dual.max<<", full parts "<<full.max<<", sum "<<total.max<<"\n";
    for (bool fixed:{true,false}) {
        const auto file=fixed?"helicity.csv":"averaged.csv";
        rows(root+"/ew-ww-current-madloop/"+file,true,fixed,
             [&](event key,ww_spins h,const auto& channel,const auto& v,const auto& text) {
            const auto& point=data.at(key);
            const auto member=members.at(channel);
            R born=point.born;
            auto value=(point.*member).projected;
            if (fixed) {
                const auto spin=point.helicity(h);
                born=spin.born*spin.born;
                value=2*spin.born*(spin.*member).projected;
            }
            auto& error=fixed?projected:averages;
            error.compare(born,v[0],text+" Born",point.born);
            error.compare(0,v[1],text+" double pole",point.born);
            error.compare(value.uv+value.ir,v[2],text+" single pole",point.born);
            error.compare(value.finite,C(v[3],v[4]),text+" finite",point.born);
        });
    }
    std::cout<<"MadLoop dual projections / averaged Born, "<<216*data.size()<<" fixed spins "
             <<projected.max<<", "<<6*data.size()<<" spin averages "<<averages.max<<"\n";
}

#ifndef CHECK_WW_SPINAS
void replay(const model& sm,const grid& data) {
    errors error;
    for (int i:{-1,1}) for (int j:{-1,1}) for (int l:{-2,0,2}) for (int r:{-2,0,2}) {
        const ww_spins h{i,j,l,r};
        const auto form=sew_ww_current(sm,"e",h);
        for (const auto& [key,event]:data) {
            const auto beam=std::get<0>(key);
            const R E=std::get<1>(key),z=std::get<2>(key);
            auto in=model_ew_inputs(sm);
            if (beam=='x') in.masses[6]=35;
            auto eval=[&](const amp_expression& x){return evaluate_ww_expression(x,sm,in,E*E,z);};
            const auto v=event.helicity(h);
            error.compare(eval(form.born).finite,v.born,"symbolic Born");
            error.compare(eval(form.exchange).finite,v.exchange,"symbolic exchange");
            error.check(eval(form.loop),v.loop,"symbolic current");
            if (E!=500 || z!=.3L) continue;
            error.check(eval(form.shifts),v.shifts,"symbolic shifts");
            auto term=[&](const auto& f,const auto& p) {
                error.check(eval(f.projected),p.projected,"symbolic dual");
                error.check(eval(f.full),p.full,"symbolic full");
            };
            term(form.fermion,v.fermion); term(form.charged,v.charged); term(form.neutral,v.neutral);
            term(form.photon,v.photon); term(form.scalar,v.scalar); term(form.partner,v.partner);
        }
    }
    for (const std::string b:{"m","l"}) {
        auto in=model_ew_inputs(sm);
        in.scale*=1.25L;
        const ww_current process(sm,b,in);
        const ww_spins h{-1,1,0,0};
        const auto form=sew_ww_current(sm,b,h);
        for (R z:{-.85L,.25L,.995L}) {
            const auto spin=process.evaluate(250000,z).helicity(h);
            error.check(evaluate_ww_expression(form.loop,sm,in,250000,z),spin.loop,b+" current");
        }
    }
    std::cout<<"648 symbolic replays, separate terms and two other lepton beams, maximum "
             <<error.max<<"\n";
}
grid points(const model& sm) {
    grid data;
    errors uv,ir,scale;
    for (char b:{'e','x'}) {
        auto in=model_ew_inputs(sm);
        if (b=='x') in.masses[6]=35;
        const ww_current process(sm,"e",in);
        in.scale*=2;
        const ww_current doubled(sm,"e",in);
        const R m=in.masses[6],w=in.mw*in.mw;
        const R sw2=1-w/(in.mz*in.mz),unit=in.alpha/(4*std::acos(-1.L));
        for (int E:{400,500,750}) for (R z:{-.64L,.3L,.79L}) {
            const R s=E*E;
            auto& v=data[{b,E,z}];
            v=process.evaluate(s,z);
            const auto other=doubled.evaluate(s,z);
            const R t=w+m*m-s/2+2*z*std::sqrt((s/4-w)*(s/4-m*m));
            const R chi=std::acosh((w+m*m-t)/(2*m*in.mw));
            for (unsigned i=0;i<36;++i) {
                const auto& x=v.amplitudes[i];
                const auto& y=other.amplitudes[i];
                const C exchange=x.exchange;
                ir.compare(x.shifts.ir,-4*unit*exchange,"external pole");
                ir.compare(x.loop.ir,4*unit*(chi/std::tanh(chi)-1)*exchange,"soft pole");
                uv.compare(x.loop.uv,(3*unit*t/(8*sw2*w))*exchange,"local pole");
                scale.compare(y.loop.finite-x.loop.finite,std::log(4.L)*(x.loop.uv+x.loop.ir),"scale");
            }
        }
    }
    std::cout<<"Maximum local UV, soft and scale residuals "<<uv.max<<", "<<ir.max<<", "<<scale.max<<"\n";
    return data;
}
#else
grid points(const model& sm) {
    grid data;
    ww_project::pair code(sm);
    errors error;
    for (int E:{400,500,750}) for (R z:{-.64L,.30L,.79L}) {
        code.set_kinematics(E*E,z);
        auto& v=data[{'e',E,z}];
        v=code.current_result();
        error.check(code.current_interference(),v.loop,"SPINAS interference");
        v.born=code.amp2();
        for (int i:{-1,1}) for (int j:{-1,1}) for (int l:{-2,0,2}) for (int r:{-2,0,2}) {
            const ww_spins h{i,j,l,r};
            auto& x=v.amplitudes.at(18*(i>0)+9*(j>0)+3*(1+l/2)+1+r/2);
            x.loop=code.current_amp(h);
            const auto born=code.amp(h);
            error.compare(born,x.born,"SPINAS tree");
            x.born=born.real();
        }
    }
    bool rejected=false;
    bool bad=false;
    try {code.set_kinematics(1,0);} catch (const std::invalid_argument&) {bad=true;}
    require(bad,"Expected rejection below threshold");
    try {code.current_amp({-1,1,0,0});} catch (const std::logic_error&) {rejected=true;}
    require(rejected,"Stale charged current after bad kinematics");
    std::cout<<"SPINAS spin amplitudes and interference error "<<error.max<<"\n";
    return data;
}
#endif
} // namespace

int main(int argc,char** argv) try {
    if (argc!=3) throw std::invalid_argument("Supply models and tests/checks directories");
    const model sm(argv[1],1,"SM",4);
    std::cout<<std::setprecision(12);
    const auto data=points(sm);
    references(data,argv[2]);
#ifndef CHECK_WW_SPINAS
    replay(sm,data);
#endif
} catch (const std::exception& error) {
    std::cerr<<error.what()<<"\n";
    return 1;
}
