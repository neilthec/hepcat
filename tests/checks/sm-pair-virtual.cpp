// Model 1. Compare amplitudes before and after numerical projection, and
// compare the spin-summed interference against independent MadLoop runs.
#include "sm_pair_virtual.hpp"
#include "sm_pair_integrals.hpp"
#include "sm_symbolic_inputs.hpp"
#include "sm_triangle.hpp"
#include "model.hpp"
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
void require(bool ok,const std::string& message) {
    if (!ok) throw std::runtime_error(message);
}

void symbolic_replay(const model& sm,const ew_inputs& in,std::array<int,4> h) {
    const R s=250000,z=.3L,mu=in.scale;
    const auto k=make_two_mass_photon(sm,"e","t",s,in);
    const auto ref=evaluate_pair_virtual(k,z,mu).helicity(h);
    const auto q=sew_pair_virtual(sm,"e","t",h);
    Algebra a;
    validation::parameters values;
    for (auto [name,x]:symbolic::bindings(sm,in)) values[name]=x;
    values["LoopS"]=s;
    values["LoopCosTheta"]=z;
    values["Pi"]=std::acos(-1.L);
    auto eval=[&](Id id){return validation::evaluate_scalar(a,id,values);};
    auto get=[&](const amp_expression& x){return validation_detail::import_expression(a,x);};
    require(std::abs(eval(get(q.born))-ref.born)<1.e-13L,"Signed Born amplitude");
    std::map<Id,Id> memo;
    std::map<std::string,pair_laurent> boxes;
    // Read the masses and arguments back from the actual expression.
    auto convert=[&](auto& self,Id id)->Id {
        if (memo.count(id)) return memo.at(id);
        auto n=a.node(id);
        const auto name="master"+std::to_string(id);
        auto arg=[&](unsigned i){return eval(n.args.at(i)).real();};
        if (n.head=="LoopPairD") {
            const int i=int(arg(0)),j=int(arg(1));
            auto t=pair_integrals({arg(2),arg(3),arg(4),arg(5),arg(6),arg(7)},
                                  {arg(8),arg(9),arg(10),arg(11)},mu);
            boxes[name]=i<0?t.metric:i==0?t.scalar:j==0?t.vector.at(i-1):t.tensor.at(i-1).at(j-1);
            return memo[id]=a.atom(name);
        }
        if (n.head=="LoopB0Prime") {
            const R v=arg(0),r=arg(1);
            require(r==arg(2) && v!=0,"Unexpected angular slope");
            // Replay against an independent equal-mass triangle moment.
            values[name]=(2*r*soft_current_triangle(r,r,v,mu)[0]-1.L)/v;
            return memo[id]=a.atom(name);
        }
        if (n.head=="LoopPairJ0" || n.head=="LoopPairJLog" ||
            n.head=="LoopPairMassLog" || n.head=="LoopPairLog") {
            const R m=arg(0),v=arg(1),lm=2*std::log(mu/m);
            const auto x=soft_current_triangle(m*m,m*m,v,mu);
            values[name]=n.head=="LoopPairJ0"?2.L*x[0]:n.head=="LoopPairJLog"?2.L*x[1]:
                         n.head=="LoopPairLog"?lm+2.L+(v-4*m*m)*x[0]:C(lm);
            return memo[id]=a.atom(name);
        }
        if (n.args.empty() || n.head=="ModelParameter") return id;
        for (auto& child:n.args) child=self(self,child);
        return memo[id]=a.call(n.head,n.args);
    };
    auto first=convert(convert,get(q.initial)),last=convert(convert,get(q.final));
    auto joined=convert(convert,get(q.interference)),total=convert(convert,get(q.loop));
    require(!boxes.empty(),"Missing connecting moments");
    for (R e:{.5L,-.5L}) {
        values["LoopEpsilon"]=e;
        for (const auto& [name,v]:boxes) values[name]=v.finite+v.ir/e;
        auto project=[&](const auto& v){return v.finite+v.single_pole/e;};
        auto x=project(ref.initial),y=project(ref.final),w=project(ref.interference);
        require(std::abs(eval(first)-x)<1.e-13L && std::abs(eval(last)-y)<1.e-13L,
                "Symbolic vertex replay");
        require(std::abs(eval(joined)-w)<2.e-12L && std::abs(eval(total)-x-y-w)<2.e-12L,
                "Symbolic connecting and total amplitudes");
    }
}

R soft_error(const two_mass_evaluator& k,R z,const pair_virtual_result& v) {
    auto r=pair_soft_pole(k,z);
    return std::max({std::abs(v.initial.single_pole+r.initial),
                     std::abs(v.final.single_pole+r.final),
                     std::abs(v.interference.single_pole+r.interference),
                     std::abs(v.virt.single_pole+r.total),std::abs(v.virt.double_pole)})/v.born;
}

void madloop(const model& sm,const ew_inputs& in,const std::string& folder,
             bool neutral,const std::string& suffix) {
    const std::string file=(neutral?"neutral":"virtual")+suffix+".csv";
    std::ifstream input(folder+"/"+file);
    std::string line;
    std::getline(input,line);
    R born=0,pole=0,finite=0,soft=0;
    std::set<std::pair<R,R>> seen;
    while (std::getline(input,line)) {
        std::replace(line.begin(),line.end(),',',' ');
        std::istringstream row(line);
        std::string tag;
        R E,z,mu,B,D,P,F;
        require((row>>tag>>E>>z>>mu>>B>>D>>P>>F) && tag=="et" && B>0,"Invalid MadLoop row");
        require(seen.emplace(E,z).second,"Repeated angle");
        auto k=make_two_mass_photon(sm,"e","t",E*E,in);
        if (!neutral) k.beam_left=k.beam_right=k.beam_yukawa=0; // electromagnetic control
        const auto v=evaluate_pair_virtual(k,z,mu);
        born=std::max({born,std::abs(v.born/B-1),std::abs(v.born/k.born(z)-1)});
        pole=std::max({pole,std::abs(v.virt.double_pole-D)/B,std::abs(v.virt.single_pole-P)/B});
        finite=std::max(finite,std::abs(v.virt.finite-F)/B);
        soft=std::max(soft,soft_error(k,z,v));
    }
    std::cout<<file<<" ("<<seen.size()<<") normalized maxima: Born "<<born
             <<", pole "<<pole<<", finite "<<finite<<", soft cancellation "<<soft<<std::endl;
    require(seen.size()==21 && born<5.e-12L && pole<5.e-12L && soft<5.e-12L,
            "Born, virtual and real pole checks");
    // Keep both direct momentum runs as diagnostics. The finite test uses
    // invariant input at the scalar boundary, with identical masses and angles.
    if (suffix=="_invariants") require(finite<3.e-10L,"MadLoop invariant input");
    if (suffix=="_precision") require(finite<1.e-12L,"MadLoop finite interference");
}

// In these MadLoop fixtures the lepton mass and Yukawa coupling were
// varied together. Compare directly to the corresponding model 1 beams.
void mass_scan(const model& sm,const ew_inputs& in,const std::string& folder,
               const std::string& suffix) {
    std::ifstream input(folder+"/mass_scan"+suffix+".csv");
    std::string line;
    std::getline(input,line);
    R born=0,pole=0,finite=0;
    std::set<std::tuple<std::string,R,R,R>> seen;
    while (std::getline(input,line)) {
        std::replace(line.begin(),line.end(),',',' ');
        std::istringstream row(line);
        std::string exchange,tag;
        R m,E,z,mu,B,D,P,F;
        require((row>>exchange>>m>>tag>>E>>z>>mu>>B>>D>>P>>F) && tag=="et" && B>0,
                "Mass scan row");
        require(seen.emplace(exchange,m,E,z).second,"Repeated mass scan point");
        const bool muon=std::abs(m-in.masses[7])<1.e-14L;
        auto k=make_two_mass_photon(sm,muon?"m":"l","t",E*E,in);
        require(std::abs(k.beam_mass-m)<1.e-14L,"Mass scan uses another parameter point");
        if (exchange=="photo") k.beam_left=k.beam_right=k.beam_yukawa=0;
        else require(exchange=="neutral","Unrecognized hard exchange");
        const auto v=evaluate_pair_virtual(k,z,mu);
        born=std::max(born,std::abs(v.born/B-1));
        pole=std::max({pole,std::abs(v.virt.double_pole-D)/B,std::abs(v.virt.single_pole-P)/B});
        finite=std::max(finite,std::abs(v.virt.finite-F)/B);
    }
    std::cout<<"Beam mass scan "<<suffix<<" ("<<seen.size()<<") normalized maxima: Born "<<born
             <<", pole "<<pole<<", finite "<<finite<<std::endl;
    require(seen.size()==84 && born<5.e-12L && pole<5.e-12L &&
            finite<(suffix=="_precision"?1.e-12L:3.e-10L),
            "Independent muon and tau beam checks");
}

void rates(const model& sm,const ew_inputs& in) {
    const R pb=389379338.L;
    for (int E:{400,500,750}) {
        auto k=make_two_mass_photon(sm,"e","t",E*E,in);
        const auto r=integrate_photonic_pair(k,in.scale,32);
        const auto fine=integrate_photonic_pair(k,in.scale,64);
        const auto shifted=integrate_photonic_pair(k,2*in.scale,32);
        auto net=std::abs(r.real.single_pole+r.virt.single_pole)/r.born;
        auto scale=std::abs(r.inclusive-shifted.inclusive)/r.born;
        auto order=std::abs(r.inclusive-fine.inclusive)/r.born;
        std::cout<<E<<" GeV B V R incl (pb) "<<r.born*pb<<" "<<r.virt.finite*pb
                 <<" "<<r.real.finite*pb<<" "<<r.inclusive*pb
                 <<" net "<<net<<" scale "<<scale<<" order "<<order<<std::endl;
        require(net<1.e-11L && scale<1.e-10L && order<1.e-8L,"Integrated cancellation or convergence");
    }
}
} // namespace

int main(int argc,char** argv) try {
    require(argc==3,"Supply model and MadLoop paths");
    const model sm(argv[1],1,"SM",4);
    const auto in=model_ew_inputs(sm);
    std::cout<<std::setprecision(12);
    for (const auto* suffix:{"","_shell","_invariants","_precision"})
        for (bool neutral:{false,true}) madloop(sm,in,argv[2],neutral,suffix);
    for (const auto* suffix:{"_invariants","_precision"}) mass_scan(sm,in,argv[2],suffix);
    rates(sm,in);
    for (const auto& k:{make_two_mass_photon(sm,"m","t",250000,in),
                        make_two_mass_photon(sm,"l","b",400,in),
                        make_two_mass_photon(sm,"l","m",400,in)}) {
        const auto v=evaluate_pair_virtual(k,-.27L,in.scale);
        auto err=soft_error(k,-.27L,v);
        std::cout<<"Mass pair "<<k.beam_mass<<" "<<k.m<<" soft cancellation "<<err<<std::endl;
        require(err<1.e-10L && std::abs(v.born/k.born(-.27L)-1)<1.e-12L,"Second mass pair");
    }
    auto k=make_two_mass_photon(sm,"e","t",250000,in);
    auto bad=[&](auto fn){
        try {fn();} catch (const std::logic_error&) {return;}
        throw std::runtime_error("Unsupported input accepted");
    };
    bad([&]{evaluate_pair_virtual(k,1,in.scale);});
    bad([&]{evaluate_pair_virtual(k,0,0);});
    bad([&]{integrate_photonic_pair(make_two_mass_photon(sm,"e","b",250000,in),in.scale);});
    bad([&]{sew_pair_virtual(sm,"e","t",{1,1,0,1});});
    k.beam_mass=0;
    bad([&]{evaluate_pair_virtual(k,0,in.scale);});
    symbolic_replay(sm,in,{-1,1,-1,1});
    symbolic_replay(sm,in,{1,1,1,1});
    std::cout<<"Signed symbolic projections passed for opposite and equal beam spins.\n";
    return 0;
} catch (const std::exception& e) {
    std::cerr<<e.what()<<'\n';
    return 1;
}
