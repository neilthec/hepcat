// Compare signed amplitudes first. Only the MadLoop check projects
// them onto the Born amplitude. Every reference table is validation-only.
#include "sm_ww_closed.hpp"
#include "model.hpp"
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
using namespace sm_loop;
using R=long double;
using C=ct_value::number;
using event=std::tuple<char,int,R>;
using key=std::pair<event,ww_spins>;
void require(bool ok,const std::string& msg) {if (!ok) throw std::runtime_error(msg);}
struct error {
    R largest{};
    void add(C got,C expected,R scale,R tolerance,const std::string& label) {
        const R diff=std::abs(got-expected)/scale;
        if (!(scale>0 && diff<=tolerance)) {
            std::ostringstream out;
            out<<std::setprecision(16)<<label<<" got "<<got<<", expected "<<expected<<", error "<<diff;
            throw std::runtime_error(out.str());
        }
        largest=std::max(largest,diff);
    }
};

template<class F> void read(const std::string& file,unsigned columns,F fn) {
    std::ifstream in(file);
    std::string line;
    require(bool(std::getline(in,line)),"Missing table "+file);
    while (std::getline(in,line)) {
        std::replace(line.begin(),line.end(),',',' ');
        std::istringstream row(line);
        char beam;
        R E,z;
        row>>beam>>E>>z;
        require(bool(row) && (beam=='e' || beam=='x') && (E==400 || E==500 || E==750)
                && (z==-.64L || z==.3L || z==.79L),"Invalid kinematics "+line);
        std::vector<R> v(columns);
        for (auto& x:v) row>>x;
        require(!row.fail() && (row>>std::ws).eof(),"Malformed data "+line);
        fn(event{beam,int(E),z},v);
    }
}

void run(const model& sm,const std::string& folder) {
    std::map<event,closed_ww_result> points;
    std::map<char,ew_inputs> inputs;
    error pole,scale,tree,loop,avg,polarized,replay;
    for (char beam:{'e','x'}) {
        auto in=model_ew_inputs(sm);
        if (beam=='x') in.masses[6]=35;
        inputs[beam]=in;
        const closed_ww p(sm,"e",in);
        in.scale*=2;
        const closed_ww q(sm,"e",in);
        for (int E:{400,500,750}) for (R z:{-.64L,.3L,.79L}) {
            auto& x=points[{beam,E,z}];
            x=p.evaluate(E*E,z);
            const auto y=q.evaluate(E*E,z);
            for (unsigned i=0;i<36;++i) {
                const auto& v=x.amplitudes[i].loop;
                pole.add(v.uv,0,1,1.e-11L,"UV");
                pole.add(v.ir,0,1,1.e-13L,"IR");
                scale.add(y.amplitudes[i].loop.finite,v.finite,1,1.e-11L,"Scale");
            }
        }
    }
    std::set<key> seen,mg;
    std::set<event> sums;
    read(folder+"/ew-ww-reference/reference.csv",18,[&](event e,const auto& v) {
        ww_spins h{int(v[0]),int(v[1]),int(v[2]),int(v[3])};
        require(seen.emplace(e,h).second,"Duplicate signed reference");
        const auto x=points.at(e).helicity(h);
        tree.add(x.born,v[7],1,1.e-11L,"Signed Born");
        loop.add(x.loop.finite,C(v[16],v[17]),1,1.e-11L,"Signed fermion loop");
        pole.add(x.loop.uv,C(v[8],v[9]),1,1.e-11L,"Feynman UV");
    });
    auto compare=[](error& m,const auto& v,unsigned j,R b,C x,R norm) {
        m.add(b,v[j],norm,1.e-10L,"MadLoop Born");
        m.add(v[j+1],0,norm,1.e-11L,"MadLoop double pole");
        m.add(v[j+6],0,norm,1.e-11L,"MadLoop single pole");
        m.add(x,C(v[j+7],v[j+8]),norm,1.e-10L,"MadLoop projection");
    };
    read(folder+"/ew-ww-madloop/averaged.csv",9,[&](event e,const auto& v) {
        require(sums.insert(e).second,"Duplicate spin average");
        const auto& x=points.at(e);
        compare(avg,v,0,x.born,x.loop.finite,x.born);
    });
    read(folder+"/ew-ww-madloop/helicity.csv",13,[&](event e,const auto& v) {
        ww_spins h{int(v[0]),int(v[1]),int(v[2]),int(v[3])};
        require(mg.emplace(e,h).second,"Duplicate fixed spin");
        const auto& p=points.at(e);
        const auto x=p.helicity(h);
        compare(polarized,v,4,x.born*x.born,2*x.born*x.loop.finite,p.born);
    });
    require(seen.size()==648 && seen==mg && sums.size()==18,"Incomplete spin or angle coverage");
    std::cout<<"648 signed Feynman amplitudes, maximum absolute differences Born "<<tree.largest
             <<", loop "<<loop.largest<<", poles "<<pole.largest<<", doubled scale "<<scale.largest<<"\n"
             <<"MadLoop maximum errors per spin-averaged Born, 18 averages "<<avg.largest
             <<", 648 fixed helicities "<<polarized.largest<<std::endl;

    // The same symbolic expression is evaluated at every point. No
    // expression is made with a numerical mass or angle inserted.
    for (int i:{-1,1}) for (int j:{-1,1}) for (int a:{-2,0,2}) for (int b:{-2,0,2}) {
        ww_spins h{i,j,a,b};
        const auto expr=sew_ww_closed(sm,"e",h);
        for (const auto& [ev,ref]:points) {
            const auto [beam,E,z]=ev;
            const auto u=ref.helicity(h);
            auto test=[&](const amp_expression& x,const ct_value& expected) {
                const auto v=evaluate_ww_expression(x,sm,inputs.at(beam),E*E,z);
                replay.add(v.finite,expected.finite,1,1.e-11L,"Expression");
                replay.add(v.uv,expected.uv,1,1.e-11L,"Expression UV");
                replay.add(v.ir,0,1,1.e-13L,"Expression IR");
            };
            test(expr.loop,u.loop);
            if (E==500 && z==.3L) {
                test(expr.shifts,u.shifts);
                test(expr.triangles,u.triangles);
                test(expr.born,ct_value{{},{},{},u.born});
            }
        }
    }
    std::cout<<"648 symbolic replays plus separate Born, shifts and triangle checks. Maximum absolute error "
             <<replay.largest<<std::endl;
}

void rates(const model& sm,const std::string& directory) {
    const closed_ww p(sm,"e",model_ew_inputs(sm));
    std::ifstream in(directory+"/ew-ww-madloop/rates.csv");
    std::string line;
    require(bool(std::getline(in,line)),"Missing MadLoop rates");
    error born,correction,total,convergence;
    std::set<int> energies;
    const R pb=389379338.L;
    while (std::getline(in,line)) {
        std::replace(line.begin(),line.end(),',',' ');
        std::istringstream row(line);
        R order,E,b,bare,ct,pole,closed,sum;
        require(bool(row>>order>>E>>b>>bare>>ct>>pole>>closed>>sum) && (row>>std::ws).eof(),
                "Bad MadLoop rate row");
        if (order!=96) continue;
        require((E==400 || E==500 || E==750) && energies.insert(int(E)).second,
                "Unexpected energy or duplicate rate");
        require(std::abs(pole)<1.e-10L*b && std::abs(bare+ct-closed)<1.e-12L*b,
                "Inconsistent MadLoop subtraction");
        const auto x=p.integrate(E*E,32),check=p.integrate(E*E,64);
        born.add(pb*x.born,b,b,1.e-10L,"Born rate");
        correction.add(pb*x.interference,closed,std::abs(closed),1.e-10L,"Closed loop rate");
        total.add(pb*(x.born+x.interference),sum,sum,1.e-10L,"Combined rate");
        convergence.add(x.born,check.born,x.born,1.e-10L,"Born convergence");
        convergence.add(x.interference,check.interference,x.born,1.e-10L,"Loop convergence");
    }
    require(energies.size()==3,"Missing high-order MadLoop comparisons");
    std::cout<<"Three MadLoop rates. Maximum relative errors Born "<<born.largest
             <<", correction "<<correction.largest<<", sum "<<total.largest
             <<", order 32 vs 64 per Born "<<convergence.largest<<std::endl;
}

template<class F> void rejects(F f) {
    try {f();} catch (const std::invalid_argument&) {return;}
    throw std::runtime_error("Invalid input accepted");
}
void guard(const model& sm) {
    const auto in=model_ew_inputs(sm);
    const closed_ww p(sm,"e",in);
    rejects([&]{closed_ww bad(sm,"t",in);});
    rejects([&]{closed_ww bad(sm,"ne",in);});
    rejects([&]{p.evaluate(4*in.mw*in.mw,0);});
    rejects([&]{p.evaluate(250000,1);});
    rejects([&]{p.integrate(250000,1);});
    rejects([&]{sew_ww_closed(sm,"e",{1,-1,1,0});});
    for (std::string name:{"m","l"}) {
        const auto r=closed_ww(sm,name,in).evaluate(250000,.3L);
        const ww_spins h{1,1,0,0};
        const auto w=sew_ww_closed(sm,name,h);
        const auto v=evaluate_ww_expression(w.loop,sm,in,250000,.3L);
        require(std::abs(v.finite-r.helicity(h).loop.finite)<1.e-11L && std::abs(v.uv)<1.e-11L,
                "Lepton beam mismatch");
    }
}
}
int main(int argc,char** argv) try {
    require(argc==3,"Expected models and check directories");
    const model sm(argv[1],1,"SM",4);
    std::cout<<std::setprecision(12);
    guard(sm);
    run(sm,argv[2]);
    rates(sm,argv[2]);
    return 0;
} catch (const std::exception& e) {
    std::cerr<<e.what()<<"\n";
    return 1;
}
