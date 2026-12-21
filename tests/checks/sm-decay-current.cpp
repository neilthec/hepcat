// Test model inputs with test_sm_decay_current models. To replay references add
// --reference tests/checks/charged-decay-reference/reference.csv
// --weak tests/checks/charged-decay-reference/weak.csv
// --madloop tests/checks/charged-decay-madloop h   (or z, w, t)
// --native  tests/checks/charged-decay-madloop h   (raw input diagnostic)
#include "model.hpp"
#include "sm_decay_current.hpp"
#include "sm_gluon_cut.hpp"
#include "sm_fermion_loop.hpp"
#include "validation_numeric.hpp"
#ifdef CHECK_SPINAS_DECAY
#include "charged.hpp"
#endif
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <set>
#include <tuple>
#include <stdexcept>

using namespace hepcat;
using namespace hepcat::sm_loop;
namespace {
using R=long double;
using C=std::complex<R>;
using std::string;
using channel=std::array<string,3>;
using channels=std::map<channel,decay_current_formula>;
R worst{}, uv{}, reference_error{};
void check(bool ok,const string& why) {
    if (!ok) throw std::runtime_error(why);
}
void close(C got,C expected,R scale,const string& why) {
    const R error=std::abs(got-expected)/scale;
    if (!(error<2.e-10L)) {
        std::cerr<<why<<" calculated "<<got<<" expected "<<expected<<" scaled "<<error<<'\n';
        throw std::runtime_error(why);
    }
    worst=std::max(worst,error);
}

// Test the symbolic spin projection after inserting the independently
// evaluated scalar coefficients. Keep 1/epsilon visible, then vary it
// numerically to distinguish the finite part from the single pole.
struct projected {
    decay_current_formula f;
    validation::parameters values;
    Algebra a;
    int bound=0;
    amp_expression scalar(C x) {
        const string name="TrialCoefficient"+std::to_string(++bound);
        values[name]=x;
        return amp_expression(a,a.atom(name),{"0","0","0"});
    }
    projected(const model& sm,const decay_current_formula& formula,const massive_current_result& ew,
              const validation::parameters& parameters)
        : f(formula),values(parameters),a(&sm.algebra()) {
        // The numerical chiral ends already include photon exchange.
        f.ew.photon.reset();
        auto endpoint=[&](massive_end& x,const massive_current_result::end& y) {
            x.vertex=scalar(y.primary.finite);
            x.counterterm=scalar(0);
            x.momentum=scalar(y.momentum.finite);
        };
        endpoint(f.ew.left,ew.left);
        endpoint(f.ew.right,ew.right);
    }
    void bind(const evaluated_line& line) {
        auto series=[&](open_series& x,const open_value& y) {
            x.uv=scalar(y.uv);
            x.double_pole=scalar(y.double_pole);
            x.single_pole=scalar(y.single_pole);
            x.finite=scalar(y.finite);
        };
        series(f.qcd->primary,line.primary);
        series(f.qcd->axial,line.axial);
        series(f.qcd->momentum,line.momentum);
        series(f.qcd->axial_momentum,line.axial_momentum);
    }
    void compare(const model& sm,const decay_current_spin& row,R scale,const string& name) {
        const auto y=decay_current_helicity(f,sm,row.first,row.second);
        auto eval=[&](const amp_expression& e){
            return validation::evaluate_scalar(a,validation_detail::import_expression(a,e),values);
        };
        close(eval(y.ew),row.ew.finite,scale,name+" EW spin projection");
        if (f.qcd) for (R pole:{2.L,-3.L}) {
            values["LoopEpsilon"]=1/pole;
            close(eval(y.qcd),row.qcd.finite+pole*(row.qcd.uv+row.qcd.ir),
                  scale,name+" QCD spin projection");
        }
    }
};

void model_points(const model& sm,channels& data) {
    const auto in=model_ew_inputs(sm);
    const R strong=model_alpha_s(sm);
    const auto params=validation::model_parameters(sm);
    unsigned spins=0, strong_channels=0, forbidden=0;
    std::map<channel,decay_current_result> calculated;
    for (const auto& fields:decay_current_channels(sm)) {
        const auto& [p,a,b]=fields;
        const string name=p+" -> "+a+" "+b;
        try {
            auto f=sew_decay_current(sm,p,a,b);
            const auto x=evaluate_decay_current(f,sm);
            const auto ew=evaluate_massive_current(f.ew,sm,in);
            check(x.born>0 && x.helicities.size()==f.states.size(),name+" invalid spin sum");
            close(x.born,ew.born,x.born,name+" Born");
            close(x.ew_pole,ew.single_pole,x.born,name+" EW pole");
            close(x.ew_finite,ew.finite,x.born,name+" EW finite");
            close(x.ew_pole,-ew.real.single_pole,x.born,name+" real photon pole");
            projected trial(sm,f,ew,params);
            if (f.qcd) {
                ++strong_channels;
                const R V=f.ew.boson=="h"?in.mh:f.ew.boson=="Z"?in.mz:in.mw;
                const auto line=evaluate_open_line(*f.qcd,sm,V*V,in,strong);
                trial.bind(line);
                const auto q=f.crossed?transition_projection(line,true):decay_projection(line);
                close(x.born,q.born,x.born,name+" QCD tree");
                close(x.qcd_pole,2*x.born*line.loop_factor*q.ratio.single_pole.real(),x.born,name+" QCD pole");
                close(x.qcd_finite,2*x.born*line.loop_factor*q.ratio.finite.real(),x.born,name+" QCD finite");
            }
            for (const auto& row:x.helicities) {
                trial.compare(sm,row,std::sqrt(x.born),name);
                const auto y=decay_current_helicity(f,sm,row.first,row.second);
                Algebra algebra(&sm.algebra());
                const auto born=validation::evaluate_scalar(algebra,validation_detail::import_expression(algebra,y.born),params);
                close(born,row.ew.tree,std::sqrt(x.born),name+" symbolic tree");
                const R residual=std::max(std::abs(row.ew.uv),std::abs(row.qcd.uv));
                close(residual,0,std::sqrt(x.born),name+" UV");
                uv=std::max(uv,residual);
                check(row.qcd.tree==C{} && y.ew.particle_count()==3,name+" coupling orders");
                if (y.born.str()=="0") {
                    check(y.ew.str()=="0" && y.qcd.str()=="0" && row.ew.finite==C{} &&
                          row.qcd.finite==C{},name+" forbidden state");
                    ++forbidden;
                } else {
                    check(y.ew.str()!="0" && (y.qcd.str()!="0")==bool(f.qcd),name+" missing symbolic term");
                }
                ++spins;
            }
            calculated.emplace(fields,x);
            check(data.emplace(fields,std::move(f)).second,name+" duplicate");
        } catch (const std::exception& e) {
            throw std::runtime_error(name+" "+e.what());
        }
    }
    // Under charge conjugation reverse both helicities. For a charged
    // vector swap the two daughter labels to put the fermion first.
    // The imaginary part of B*V is unchanged by this operation.
    for (const auto& [key,x]:calculated) {
        const auto& [p,a,b]=key;
        if (p!="W+" && p!="t") continue;
        const bool swap=p=="W+";
        const auto& y=calculated.at({sm.antiparticle(p),sm.antiparticle(swap?b:a),
                                    sm.antiparticle(swap?a:b)});
        for (const auto& r:x.helicities) {
            const auto other=std::find_if(y.helicities.begin(),y.helicities.end(),[&](const auto& row) {
                return row.first==-(swap?r.second:r.first) && row.second==-(swap?r.first:r.second);
            });
            check(other!=y.helicities.end(),"Missing CP spin pair");
            close(std::norm(r.ew.tree),std::norm(other->ew.tree),x.born,"CP Born");
            for (auto order : {&decay_current_spin::ew,&decay_current_spin::qcd}) {
                const auto& q=*other;
                close(std::conj(r.ew.tree)*(r.*order).finite,std::conj(q.ew.tree)*(q.*order).finite,
                      x.born,"CP complex finite");
            }
        }
    }
    auto reject=[](auto attempt) {
        try { attempt(); } catch (const std::invalid_argument&) { return; }
        throw std::logic_error("Invalid decay request accepted");
    };
    reject([&]{ sew_decay_current(sm,"Z","ne","Ne"); });
    reject([&]{ sew_decay_current(sm,"W-","Ne","e"); });
    reject([&]{ decay_current_helicity(data.at({"t","b","W+"}),sm,-1,1); });
    reject([&]{ decay_current_helicity(data.at({"W+","ne","E"}),sm,1,-1); });

    std::cout<<data.size()<<" physical decays, "<<strong_channels<<" QCD, "<<spins
             <<" spin pairs, "<<forbidden<<" excluded. Largest absolute UV "<<uv
             <<", scaled residual "<<worst<<'\n';
    check(data.size()==28 && strong_channels==16 && spins==104 && forbidden==20,"Channel inventory");
}

// Independent benchmarks. Preserve complex amplitudes and both poles
// until the final contraction, even for tree-suppressed helicities.
struct replay {
    const model& sm;
    ew_inputs inputs;
    R alpha_s;
    validation::parameters params;
#ifdef CHECK_SPINAS_DECAY
    std::map<std::pair<channel,int>,charged_project::decay> values;
#else
    channels formulas;
    std::map<std::pair<channel,int>,decay_current_result> values;
#endif

    explicit replay(const model& table)
        : sm(table), inputs(model_ew_inputs(sm)), alpha_s(model_alpha_s(sm)),
          params(validation::model_parameters(sm)) {}
    R mass(const string& field) const {
        const auto& key=sm.particle(field).mass;
        return key=="0"?0:params.at(key).real();
    }
    int scale(R mu) const {
        const int n=mu>1.5L*inputs.mz?2:1;
        close(mu,n*inputs.mz,inputs.mz,"Scale");
        return n;
    }
    const decay_current_result& evaluate(const channel& fields,int n) {
        auto key=std::make_pair(fields,n);
        if (!values.count(key)) {
            const auto& [p,a,b]=fields;
#ifdef CHECK_SPINAS_DECAY
            values.try_emplace(key,sm,p,a,b,n*inputs.mz);
#else
            if (!formulas.count(fields)) formulas.emplace(fields,sew_decay_current(sm,p,a,b));
            auto in=inputs;
            in.scale*=n;
            values.emplace(key,evaluate_decay_current(formulas.at(fields),sm,in,alpha_s));
#endif
        }
#ifdef CHECK_SPINAS_DECAY
        return values.at(key).reduced();
#else
        return values.at(key);
#endif
    }
};
template<class Function> void rows(const string& path,unsigned expected,const Function& read) {
    std::ifstream file(path);
    string line;
    check(bool(std::getline(file,line)),"Missing reference "+path);
    unsigned count=0;
    while (std::getline(file,line)) {
        std::replace(line.begin(),line.end(),',',' ');
        std::istringstream row(line);
        try {
            read(row);
            string trailing;
            check(bool(row) && !(row>>trailing),"Unexpected reference columns");
        } catch (const std::exception& e) {
            throw std::runtime_error(path+" row "+std::to_string(count+2)+" "+line+" "+e.what());
        }
        ++count;
    }
    check(count==expected,"Incomplete reference "+path);
}
const decay_current_spin* helicity(const decay_current_result& x,int h,int j) {
    for (const auto& row:x.helicities)
        if (row.first==h && row.second==j) return &row;
    return nullptr;
}
void external(C result,C expected,R normalization,const string& location,R tol=2.e-9L) {
    const auto err=std::abs(result-expected)/normalization;
    if (!(err<tol)) {
        std::cerr<<location<<" calculated "<<result<<" expected "<<expected<<" scaled "<<err<<'\n';
        throw std::runtime_error(location);
    }
    reference_error=std::max(reference_error,err);
}
void reference(const model& sm,const string& file,bool weak) {
    replay test(sm);
    std::set<std::tuple<channel,int,string,int,int>> seen;
    rows(file,weak?120:156,[&](auto& row) {
        string p,f,g,sector;
        int h,j;
        R m,mu,weight,tree,u,i,k,re,im,cu,ci,cr,U,I,K,F,G;
        row>>p>>f;
        if (weak) {
            check(p=="W+" || p=="W-" || p=="t" || p=="T","Charged decay fields");
            row>>g;
        } else {
            check(p=="Z" || p=="h","Neutral decay fields");
            row>>m;
            g=sm.antiparticle(f);
        }
        row>>mu>>h>>j>>sector>>weight>>tree>>u>>i>>k>>re>>im>>cu>>ci>>cr>>U>>I>>K>>F>>G;
        check(bool(row),"Missing Feynman columns");
        const channel key{p,f,g};
        const int n=test.scale(mu);
        check(seen.emplace(key,n,sector,h,j).second,"Duplicate Feynman row");
        const auto& x=test.evaluate(key,n);
        const auto* r=helicity(x,h,j);
        check(r && (sector=="ew" || (sector=="qcd" && sm.particle(f).color==3)) &&
              std::abs(r->ew.tree)>0,"Unexpected Feynman projection");
        if (!weak) close(m,test.mass(f),m,"Fermion mass");
        close(r->weight,weight,1,"Spin and color weight");
        const auto& a=sector=="ew"?r->ew:r->qcd;
        const C phase=std::conj(r->ew.tree)/std::abs(r->ew.tree);
        const R norm=std::sqrt(x.born);
        external(phase*r->ew.tree,tree,norm,"Signed tree");
        external(phase*a.uv,U,norm,"Signed UV");
        external(phase*a.ir,C(I,K),norm,"Signed IR");
        external(phase*a.finite,C(F,G),norm,"Signed finite");
        external(u+cu,U,norm,"UV assembly");
        external(C(i+ci,k),C(I,K),norm,"IR assembly");
        external(C(re+cr,im),C(F,G),norm,"Finite assembly");
    });
    check(test.values.size()==(weak?24u:32u),"Missing scales or families");
    std::cout<<seen.size()<<" signed Feynman coefficients. Largest scaled error "
             <<reference_error<<'\n';
}

channel physical(const model& sm,const string& group,const string& name) {
    if (group=="h" || group=="z") return {group=="h"?"h":"Z",name,sm.antiparticle(name)};
    if (group=="t") {
        check(name=="t" || name=="T","Bad top channel");
        return name=="t"?channel{"t","b","W+"}:channel{"T","B","W-"};
    }
    check(group=="w" && name.size()==2 && (name[1]=='+' || name[1]=='-'),"Expected W channel");
    const std::map<char,std::pair<string,string>> pairs{
        {'e',{"ne","e"}},{'m',{"nm","m"}},{'l',{"nl","l"}},{'u',{"u","d"}},{'c',{"c","s"}}};
    const auto& [a,b]=pairs.at(name[0]);
    return name[1]=='+'?channel{"W+",a,sm.antiparticle(b)}:channel{"W-",b,sm.antiparticle(a)};
}

// Squared rotation from the first daughter axis to the parent spin axis.
// This multiplies the complete complex interference, without changing its phase.
R rotate(int spin,int h,int m,R c) {
    if (std::abs(m)>spin) return 0;
    if (!spin) return 1;
    if (spin==1) return (1+h*m*c)/2;
    if (!h && !m) return c*c;
    if (!h || !m) return (1-c*c)/2;
    const R d=(1+h*m*c/4)/2;
    return d*d;
}

// Real on-shell field shifts omit a finite phase for a parent with an
// open charged-current cut. Compare both external ends with the complete
// complex left residue. No three-point value enters this determination.
struct phases { R sewn, reference; };
std::map<string,phases> left_residues(const replay& test,const string& directory) {
    const std::map<string,string> partner{{"e","ne"},{"m","nm"},{"l","nl"},
        {"u","d"},{"c","s"},{"t","b"},{"d","u"},{"s","c"},{"b","t"}};
    std::map<string,phases> result;
    const auto& in=test.inputs;
    const R sw2=1-in.mw*in.mw/(in.mz*in.mz);
    const fermion_loop loop(test.sm,in,test.alpha_s);
    rows(directory+"/residues.csv",partner.size(),[&](auto& row) {
        string field;
        R mass,other,w,ref,control,delta;
        row>>field>>mass>>other>>w>>ref>>control>>delta;
        check(bool(row),"Missing residue columns");
        const R m=test.mass(field),n=test.mass(partner.at(field)),s=m*m,b=in.mw*in.mw;
        close(mass,m,m,"Residue mass");
        close(other,n,std::max(1.L,n),"Residue partner");
        close(w,in.mw,in.mw,"Residue charged boson");
        const auto f=loop.self_energy(field,s,fermion_sector::weak);
        check(f.slope_defined,"Undefined weak derivative");
        const R sewn=std::imag(f.left.value.finite+s*(f.left.slope.finite+f.right.slope.finite)
                               +2*m*f.scalar.slope.finite);
        const R x=s-n*n-b;
        const R cut=m>n+in.mw ? in.alpha*x*std::sqrt(x*x-4*n*n*b)/(8*sw2*b*s) : 0;
        close(sewn,control,1,"Independent absorptive residue");
        close(ref-control,delta,1,"Residue difference");
        close(delta,cut,1,"Charged-current two-body cut");
        check(result.emplace(field,phases{sewn,ref}).second,"Duplicate residue");
    });
    return result;
}

void madloop(const model& sm,const string& directory,const string& group,bool native) {
    replay test(sm);
    check(group=="h" || group=="z" || group=="w" || group=="t","Unknown parent group");
    const auto phases_by_field=group=="t"?left_residues(test,directory):std::map<string,phases>{};
    const unsigned samples=group=="w"?56:group=="t"?16:52;
    const auto prefix=directory+"/"+(native?"native-":"")+group;
    for (bool fixed:{false,true}) {
        reference_error=0;
        R max_pole=0,max_finite=0,max_unmatched=0;
        string worst_channel;
        std::set<std::tuple<channel,int,string,int,int,int,int>> seen;
        const unsigned expected=samples*(fixed?(group=="h"?4:12):1);
        rows(prefix+(fixed?"-helicity.csv":"-averaged.csv"),expected,[&](auto& row) {
            string name,sector;
            R m1,m2,m3,mu,z,tree,dbl,bare,real,ct,shift,pole,finite,imag,ipole;
            int parent=0,h=0,j=0;
            row>>name>>sector>>m1>>m2>>m3>>mu>>z;
            if (fixed) row>>parent>>h>>j;
            row>>tree>>dbl>>bare>>real>>ct>>shift>>pole>>finite>>imag>>ipole;
            check(bool(row),"Missing MadLoop columns");
            const auto key=physical(sm,group,name);
            const auto& [p,a,b]=key;
            const int n=test.scale(mu),angle=z>0?0:1;
            close(z,angle?-.27L:.6L,1,"Polar angle");
            // MadLoop orders the antitop final state as W- then B.
            if (p=="T") { std::swap(m2,m3); std::swap(h,j); z=-z; }
            check(seen.emplace(key,n,sector,angle,parent,h,j).second,"Duplicate MadLoop row");
            const auto& x=test.evaluate(key,n);
            close(m1,test.mass(p),m1,"Parent mass");
            close(m2,test.mass(a),std::max(1.L,m2),"First mass");
            close(m3,test.mass(b),std::max(1.L,m3),"Second mass");
            check(sector=="EW" || (sector=="QCD" && sm.particle(a).color==3),"Coupling order");
            const auto spin=sm.particle(p).spin2;
            if (fixed) {
                auto slot=[](int h,int s) {return std::abs(h)<=s && (s-h)%2==0;};
                check(slot(parent,spin) && slot(h,1) && slot(j,sm.particle(b).spin2),"Invalid helicity");
            }
            R B=0;
            C P{},F{};
            for (const auto& axis:x.helicities) {
                if (fixed && (axis.first!=h || axis.second!=j)) continue;
#ifdef CHECK_SPINAS_DECAY
                const auto& exported=test.values.at({key,n});
                const auto r=fixed ? exported.amp(parent,h,j,charged_project::direction(z)) : axis;
                const R w=r.weight*(fixed ? spin+1 : 1);
                if (fixed) close(std::norm(r.ew.tree),rotate(spin,parent,h-j,z)*std::norm(axis.ew.tree),
                                 x.born,"SPINAS helicity rotation");
#else
                const auto& r=axis;
                const R w=r.weight*(fixed?(spin+1)*rotate(spin,parent,h-j,z):1);
#endif
                const auto& q=sector=="EW"?r.ew:r.qcd;
                const C factor=2*w*std::conj(r.ew.tree);
                B+=w*std::norm(r.ew.tree);
                P+=factor*(q.uv+q.ir);
                F+=factor*q.finite;
            }
            external(B,tree,x.born,"MadLoop Born");
            external(0,dbl,x.born,"MadLoop double pole");
            C target(finite,imag);
            max_unmatched=std::max(max_unmatched,std::abs(F-target)/x.born);
            if (spin==1 && sector=="EW") {
                // One half a field residue in V, one full residue in 2 B* V.
                // Charge conjugation preserves the absorptive part.
                const auto& l=phases_by_field.at(p=="T"?sm.antiparticle(p):p);
                F+=C(0,B*l.sewn);
                target+=C(0,tree*l.reference);
            }
            if (native) {
                // Retain the size of the discrepancy when the scalar
                // functions receive rounded shell invariants. Do not
                // relabel this diagnostic as a matched-input comparison.
                const auto u=std::abs(P-C(pole,ipole))/x.born;
                const auto v=std::abs(F-target)/x.born;
                check(std::isfinite(u) && std::isfinite(v),"Nonfinite raw residual");
                if (std::max(u,v)>std::max(max_pole,max_finite)) worst_channel=name+" "+sector;
                max_pole=std::max(max_pole,u);
                max_finite=std::max(max_finite,v);
            } else {
                external(P,C(pole,ipole),x.born,"MadLoop complex pole");
                external(F,target,x.born,"MadLoop complex finite");
            }
            external(bare+ct,pole,x.born,"MadLoop UV assembly");
            external(real+shift,finite,x.born,"MadLoop finite assembly");
        });
        std::cout<<group<<" MadLoop "<<seen.size()<<(fixed?" polarized":" averaged")<<" rows. ";
        if (!phases_by_field.empty()) std::cout<<"Largest real-shift discrepancy "<<max_unmatched
            <<". After matching absorptive residues, ";
        if (native) std::cout<<"Native diagnostic only, largest scaled pole "<<max_pole
                             <<", finite "<<max_finite<<", worst channel "<<worst_channel<<'\n';
        else std::cout<<"Largest scaled error "<<reference_error<<'\n';
    }
}
} // namespace

int main(int argc,char** argv) try {
    check(argc>=2,"Pass the elementary models directory");
    const model sm(argv[1],1,"SM",4);
    if (argc==2) {
        channels data;
        model_points(sm,data);
    } else if (argc==4 && (string(argv[2])=="--reference" || string(argv[2])=="--weak")) {
        reference(sm,argv[3],string(argv[2])=="--weak");
    } else if (argc==5 && (string(argv[2])=="--madloop" || string(argv[2])=="--native")) {
        madloop(sm,argv[3],argv[4],string(argv[2])=="--native");
    } else throw std::invalid_argument("Expected models [--reference CSV | --weak CSV | (--madloop|--native) DIRECTORY h|z|w|t]");
} catch (const std::exception& e) {
    std::cerr<<e.what()<<'\n';
    return 1;
}
