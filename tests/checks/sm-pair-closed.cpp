// CTest supplies the model, independent conventional calculation and MadLoop.
#include "model.hpp"
#include "sm_pair_closed.hpp"
#include "sm_symbolic_inputs.hpp"
#include "sm_weak_sewing.hpp"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <tuple>

using namespace hepcat;
using namespace hepcat::sm_loop;
namespace {
using R=long double;
using C=std::complex<R>;
using V=ct_value;

void check(bool ok,const std::string& why) {
    if (!ok) throw std::runtime_error(why);
}
struct errors {
    R largest=0;
    void compare(C x,C y,R scale,const std::string& what,R tolerance=2.e-12L) {
        const R d=std::abs(x-y)/scale;
        if (!(scale>0 && d<tolerance)) {
            std::cerr<<std::setprecision(16)<<what<<": "<<x<<" vs "<<y<<", normalized "<<d<<'\n';
            throw std::runtime_error(what);
        }
        largest=std::max(largest,d);
    }
};

void conventional(const model& sm,const std::string& path) {
    std::ifstream rows(path+"/reference.csv");
    std::string line;
    std::getline(rows,line);
    errors finite,subtraction,poles;
    std::set<std::pair<std::string,int>> seen;
    while (std::getline(rows,line)) {
        std::replace(line.begin(),line.end(),',',' ');
        std::istringstream row(line);
        std::string type;
        int e;
        check((row>>type>>e) && seen.emplace(type,e).second,"Reference row");
        auto in=model_ew_inputs(sm);
        if (type=="heavy") in.masses[6]=35;
        else check(type=="model1","Unexpected input");
        const auto f=closed_pair(sm,"e","t",in).factors(e*e);
        for (auto x:{f.photon,f.mixing,f.weak,f.longitudinal,f.higgs}) {
            R re,im;
            check(bool(row>>re>>im),"Missing reference component");
            finite.compare(x.finite,{re,im},std::abs(C(re,im)),"Complex Feynman coefficient");
            poles.compare(x.uv,0,1,"Separate UV poles");
            poles.compare(x.ir,0,1,"Separate IR poles");
        }
        const auto d=electroweak(sm,in).on_shell(ew_sector::fermions);
        for (auto x:{d.charge,d.sine,d.cosine,d.vev,d.mw2,d.mz2,d.mh2,d.tadpole}) {
            R real;
            check(bool(row>>real),"Missing reference shift");
            subtraction.compare(x.finite,real,std::abs(real),"On-shell shift");
        }
    }
    check(seen.size()==6,"Incomplete conventional calculation");
    std::cout<<"30 complex coefficients, max relative difference "<<finite.largest
             <<", shifts "<<subtraction.largest<<", max absolute pole "<<poles.largest<<std::endl;
}

void madloop(const model& sm,const std::string& path,bool neutral) {
    const std::string name=neutral?"neutral":"photon";
    std::ifstream rows(path+"/"+name+".csv");
    std::string line;
    std::getline(rows,line);
    errors born,finite,pole,physical;
    std::set<std::tuple<std::string,R,R>> seen;
    std::map<std::string,closed_pair> cache;
    while (std::getline(rows,line)) {
        std::replace(line.begin(),line.end(),',',' ');
        std::istringstream row(line);
        std::string channel;
        R E,z,mu,B,D,U,F,ctU,ctF,P,Virt;
        check((row>>channel>>E>>z>>mu>>B>>D>>U>>F>>ctU>>ctF>>P>>Virt) &&
              B>0 && seen.emplace(channel,E,z).second,"Invalid MadLoop row");
        auto in=model_ew_inputs(sm);
        const bool heavy=channel=="xt";
        if (heavy) in.masses[6]=35; // external and internal mass and Yukawa together
        const std::string beam=heavy?"e":channel.substr(0,1);
        in.scale=mu;
        const auto& proc=cache.try_emplace(channel,sm,beam,"t",in).first->second;
        const R s=E*E;
        R tree{};
        V v;
        if (neutral) {
            const auto a=proc.evaluate(s,z);
            tree=a.born;
            v=a.loop;
        } else {
            auto k=make_two_mass_photon(sm,beam,"t",s,in);
            k.beam_left=k.beam_right=k.beam_yukawa=0;
            tree=k.born(z);
            v=2*tree*proc.factors(s).photon;
        }
        born.compare(tree,B,B,line);
        pole.compare(D,0,B,line);
        pole.compare(U+ctU,P,B,line);
        pole.compare(v.uv+v.ir,P,B,line);
        finite.compare(F+ctF,Virt,B,line);
        finite.compare(v.finite.real(),Virt,B,line);
        if (!heavy) physical.compare(v.finite.real(),Virt,B,line);
    }
    check(seen.size()==84 && cache.size()==4,"Incomplete MadLoop test");
    std::cout<<name<<" MadLoop 63 model points + 21 mass diagnostics, max / Born: tree "
             <<born.largest<<", pole "<<pole.largest<<", finite "<<finite.largest
             <<", model finite "<<physical.largest<<std::endl;
}

// Replace every symbolic moment at its actual arguments. Repeat with
// the common UV constant shifted to exercise the on-shell cancellations.
void replay(const model& sm,const ew_inputs& in,const closed_pair& proc,
            std::array<int,4> h,errors& worst) {
    const R s=250000,z=.3L;
    const auto a=sew_pair_closed(sm,"e","t",h);
    const auto spin=proc.evaluate(s,z).helicity(h);
    Algebra ar;
    validation::parameters v;
    for (auto [key,val]:symbolic::bindings(sm,in)) v[key]=val;
    v["LoopS"]=s;
    v["LoopCosTheta"]=z;
    v["Pi"]=std::acos(-1.L);
    auto eval=[&](Id id){return validation::evaluate_scalar(ar,id,v);};
    auto get=[&](const amp_expression& x){return validation_detail::import_expression(ar,x);};
    worst.compare(eval(get(a.born)),spin.born,std::max(1.e-8L,std::abs(spin.born)),"Signed Born");
    for (R shift:{0.L,7.L}) {
        std::map<Id,Id> memo;
        auto bind=[&](auto& self,Id id)->Id {
            if (memo.count(id)) return memo.at(id);
            auto n=ar.node(id);
            if (n.args.empty() || n.head=="ModelParameter") return id;
            for (auto& child:n.args) child=self(self,child);
            const auto key="closed"+std::to_string(id);
            if (n.head=="LoopRealPart") v[key]=eval(n.args.at(0)).real();
            else if (n.head=="LoopB0" || n.head=="LoopB1" || n.head=="LoopB2") {
                auto num=[&](unsigned i){return eval(n.args.at(i)).real();};
                const auto t=sewing_detail::bubble_moments(num(1),num(2),num(0),in.scale*in.scale);
                const auto& b=t.at(n.head.back()-'0').value;
                v[key]=b.finite+shift*b.uv;
            } else return memo[id]=ar.call(n.head,n.args);
            return memo[id]=ar.atom(key);
        };
        auto compare=[&](const amp_expression& x,V ref) {
            worst.compare(eval(bind(bind,get(x))),ref.finite,std::max(1.e-8L,std::abs(ref.finite)),
                          "Symbolic closed-fermion projection",2.e-10L);
        };
        compare(a.photon,spin.photon);
        compare(a.mixing,spin.mixing);
        compare(a.weak,spin.weak);
        compare(a.longitudinal,spin.longitudinal);
        compare(a.higgs,spin.higgs);
        compare(a.loop,spin.loop);
    }
}

void projections(const model& sm) {
    auto in=model_ew_inputs(sm);
    closed_pair proc(sm,"e","t",in);
    errors symbolic,angular,scales;
    for (int a:{-1,1}) for (int b:{-1,1}) for (int c:{-1,1}) for (int d:{-1,1})
        replay(sm,in,proc,{a,b,c,d},symbolic);
    std::cout<<"16 signed helicities and UV-shift replay, max scaled difference "
             <<symbolic.largest<<std::endl;
    auto other=in;
    other.scale*=2;
    for (const auto& fields:{std::pair{"e","t"},std::pair{"m","b"},std::pair{"l","m"}}) {
        const closed_pair c(sm,fields.first,fields.second,in),d(sm,fields.first,fields.second,other);
        for (R E:{400,500,750}) {
            const R s=E*E;
            const auto k=make_two_mass_photon(sm,fields.first,fields.second,s,in);
            R sum=0,tree=0;
            for (R z:{-std::sqrt(.6L),0.L,std::sqrt(.6L)}) {
                const auto a=c.evaluate(s,z);
                angular.compare(a.born,k.born(z),a.born,"Born from spin sum");
                // Three Gauss nodes, independent of the two-node integration.
                const R weight=z==0?8.L/9:5.L/9;
                sum+=weight*a.loop.finite.real();
                tree+=weight*a.born;
            }
            const R flux=std::sqrt((s-4*k.m*k.m)/(s-4*k.beam_mass*k.beam_mass))/(32*std::acos(-1.L)*s);
            const auto result=c.integrate(s);
            angular.compare(c.born_rate(s),flux*tree,c.born_rate(s),"Born integral");
            angular.compare(result,flux*sum,std::abs(result),"Angular integral");
            scales.compare(result,d.integrate(s),std::abs(result),"Scale check");
        }
    }
    std::cout<<"Nine integrals, relative order check "<<angular.largest
             <<", scale check "<<scales.largest<<std::endl;
    // At the internal top threshold the value is finite. Its derivative
    // is singular, so a request for the derivative must still be rejected.
    const auto s0=4*in.masses[0]*in.masses[0];
    const closed_pair lighter(sm,"m","b",in);
    const auto threshold=lighter.integrate(s0);
    check(std::isfinite(threshold) && threshold!=0,"Internal threshold value");
    const auto above=lighter.integrate(s0*(1+1.e-10L));
    check(std::abs(threshold/above-1)<1.e-8L,"Above-threshold limit");
    bool singular=false;
    try {electroweak(sm,in).self_energy(ew_channel::zz,s0,ew_sector::fermions);}
    catch(const std::domain_error&){singular=true;}
    check(singular,"Singular slope was accepted");
    auto reject=[&](auto run) {
        try {run();} catch (const std::invalid_argument&) {return;}
        throw std::runtime_error("Invalid closed-pair input accepted");
    };
    reject([&]{proc.evaluate(in.mz*in.mz,.3L);});
    reject([&]{proc.evaluate(250000,1);});
    reject([&]{closed_pair same(sm,"e","e",in);});
    reject([&]{sew_pair_closed(sm,"e","t",{1,0,1,1});});
    in.masses[4]=0;
    reject([&]{closed_pair massless(sm,"e","t",in);});
}
} // namespace

int main(int argc,char** argv) try {
    check(argc==4,"Supply model and both independent comparison directories");
    const model sm(argv[1],1,"SM",4);
    std::cout<<std::setprecision(10);
    conventional(sm,argv[2]);
    madloop(sm,argv[3],false);
    madloop(sm,argv[3],true);
    projections(sm);
    return 0;
} catch(const std::exception& error) {
    std::cerr<<error.what()<<'\n';
    return 1;
}
