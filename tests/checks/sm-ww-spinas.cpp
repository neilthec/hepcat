// Exercise the generated program as a client. Each interference below
// uses its SPINAS Born amplitude and the signed one-loop coefficients.
#include "ww.hpp"
#include "loop_integral.hpp"
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <set>
#include <sstream>

namespace {
using namespace ww_project;
using R=long double;
using C=std::complex<R>;
using event=std::pair<R,R>;

struct sample {
    std::map<spin,std::pair<C,C>> signed_amplitudes;
    R square;
    C interference;
};
void check(bool ok,const std::string& message) {
    if (!ok) throw std::runtime_error(message);
}

struct error {
    R worst{};
    void compare(C got,C expected,R scale,R tolerance,const std::string& name) {
        const auto d=std::abs(got-expected)/scale;
        if (!(scale>0 && d<=tolerance)) {
            std::ostringstream why;
            why<<std::setprecision(17)<<name<<" got "<<got<<" expected "<<expected
               <<", discrepancy "<<d;
            throw std::runtime_error(why.str());
        }
        worst=std::max(worst,d);
    }
};

template<class F> void rows(const std::string& path,F fn) {
    std::ifstream in(path);
    std::string line;
    check(bool(std::getline(in,line)),"Missing comparison input "+path);
    while (std::getline(in,line)) {
        std::replace(line.begin(),line.end(),',',' ');
        std::istringstream row(line);
        std::string channel;
        event key;
        row>>channel>>key.first>>key.second;
        check(bool(row),"Invalid event "+line);
        if (channel!="e") continue; // Only the model 1 beam in this export.
        fn(key,row,line);
        check(!row.fail() && (row>>std::ws).eof(),"Missing or unexpected data "+line);
    }
}

void compare(const std::map<event,sample>& events,const std::string& path) {
    std::set<std::pair<event,spin>> signs;
    error born,loop;
    rows(path+"/ew-ww-reference/reference.csv",[&](event key,auto& row,const auto& line) {
        spin h;
        for (int& v:h) row>>v;
        R tree,uv,uv_im,re,im,part;
        row>>part>>part>>part>>tree>>uv>>uv_im;
        for (unsigned i=0;i<6;++i) row>>part;
        row>>re>>im;
        check(row && signs.emplace(key,h).second,"Duplicate or incomplete comparison "+line);
        const auto& a=events.at(key).signed_amplitudes.at(h);
        born.compare(a.first,tree,1,5.e-12L,"Signed tree "+line);
        loop.compare(a.second,{re,im},1,5.e-11L,"Signed virtual "+line);
    });
    check(signs.size()==36*events.size(),"Missing Feynman amplitudes");
    std::cout<<signs.size()<<" signed Feynman amplitudes, maximum absolute Born and loop differences "
             <<born.worst<<" "<<loop.worst<<'\n';

    std::set<event> averages;
    std::set<std::pair<event,spin>> polarized;
    error square,interference;
    for (bool fixed:{false,true}) {
        const auto file=fixed?"helicity.csv":"averaged.csv";
        rows(path+"/ew-ww-madloop/"+file,[&](event key,auto& row,const auto& line) {
            const auto& a=events.at(key);
            R born_sum=a.square;
            C projected=a.interference;
            if (fixed) {
                spin h{};
                for (int& v:h) row>>v;
                check(row && polarized.emplace(key,h).second,"Repeated or missing helicity "+line);
                const auto& [tree,v]=a.signed_amplitudes.at(h);
                born_sum=std::norm(tree);
                projected=2.L*std::conj(tree)*v;
            } else check(averages.insert(key).second,"Duplicate spin average "+line);
            R b,part,re,im;
            row>>b;
            for (unsigned i=0;i<6;++i) row>>part;
            row>>re>>im;
            check(bool(row),"Missing MadLoop coefficient "+line);
            // A polarized Born amplitude can vanish. Use the complete
            // spin average at this angle as the common normalization.
            square.compare(born_sum,b,a.square,1.e-10L,"MadGraph Born "+line);
            interference.compare(projected,{re,im},a.square,1.e-9L,"MadLoop projection "+line);
        });
    }
    check(averages.size()==events.size() && polarized==signs,"Missing MadLoop samples");
    std::cout<<averages.size()<<" MadLoop spin averages and "<<polarized.size()
             <<" polarized products, maximum Born and complex interference differences"
             <<" in units of the Born spin average "<<square.worst<<" "<<interference.worst<<'\n';
}

template<class F> void rejects(F fn) {
    try {fn();} catch(const std::logic_error&) {return;}
    throw std::runtime_error("Invalid event or spin accepted");
}

void verify(const hepcat::model& sm,const std::string& path) {
    pair p(sm);
    rejects([&]{p.amp2();});
    rejects([&]{p.virtual_amp2();});
    rejects([&]{p.set_kinematics(4*inputs().mw*inputs().mw,0);});
    rejects([&]{p.set_kinematics(250000,1.1L);});
    std::map<event,sample> events;
    error signed_tree,pole,consistency;
    for (R energy:{400.L,500.L,750.L}) for (R z:{-.64L,.3L,.79L}) {
        const R s=energy*energy;
        p.set_kinematics(s,z);
        rejects([&]{p.amp({1,-1,1,0});});
        auto& a=events[{energy,z}];
        a.square=p.amp2();
        a.interference=p.interference();
        const auto& full=p.virtual_result();
        for (int i:{-1,1}) for (int j:{-1,1}) for (int l:{-2,0,2}) for (int r:{-2,0,2}) {
            const spin h{i,j,l,r};
            const auto v=p.virtual_amp(h);
            a.signed_amplitudes[h]={p.amp(h),v.finite};
            signed_tree.compare(p.amp(h),full.helicity(h).born,1,5.e-12L,"SPINAS Born");
            pole.compare(v.uv,0,1,1.e-11L,"Residual UV pole");
            pole.compare(v.ir,0,1,1.e-11L,"Residual IR pole");
        }
        consistency.compare(a.square,full.born,a.square,1.e-11L,"SPINAS spin average");
        consistency.compare(a.interference,full.loop.finite,a.square,1.e-11L,"SPINAS interference");

        // Supply the same event boosted out of the scattering plane.
        const R e=energy/2,m=inputs().mw;
        const auto k=std::sqrt(e*e-w.mass*w.mass),q=std::sqrt(e*e-m*m);
        const auto x=q*std::sqrt(1-z*z);
        const R p1[]{1.25L*e,0,.75L*e,k},p2[]{1.25L*e,0,.75L*e,-k};
        const R p3[]{1.25L*e,x,.75L*e,q*z},p4[]{1.25L*e,-x,.75L*e,-q*z};
        p.set_momenta(p1,p2,p3,p4);
        consistency.compare(p.amp2(),a.square,a.square,1.e-11L,"Momentum input");
        consistency.compare(p.virtual_amp2(),a.interference.real(),a.square,1.e-11L,"Boosted interference");
        rejects([&]{p.set_momenta(p1,p2,p3,p3);});
        rejects([&]{p.virtual_amp2();});
    }
    std::cout<<"Maximum signed SPINAS Born difference "<<signed_tree.worst
             <<", residual pole "<<pole.worst<<", spin average consistency / Born "<<consistency.worst<<'\n';
    check(std::string(beam)=="e","Expected the electron export for the independent checks");
    compare(events,path);

    // Compare the linked rate to a separate integration of the SPINAS
    // event weights. Cluster nodes near the forward neutrino pole.
    constexpr R s=250000;
    p.set_kinematics(s,.3L);
    const auto saved=p.interference();
    const auto rate=p.integrate(s,32);
    check(p.interference()==saved,"Integration changed the saved event");
    const R beta=std::sqrt((s-4*inputs().mw*inputs().mw)/(s-4*w.mass*w.mass));
    const R flux=beta/(32*std::acos(-1.L)*s);
    R tree=0,correction=0;
    for (auto [u,weight]:hepcat::loop_sewing::integral::unit_rule(64)) {
        const R d=8*u*u*u*weight*flux;
        p.set_kinematics(s,1-2*u*u*u*u);
        tree+=d*p.amp2();
        correction+=d*p.virtual_amp2();
    }
    error integral;
    integral.compare(tree,rate.born,tree,1.e-10L,"Integrated SPINAS tree");
    integral.compare(correction,rate.interference,tree,1.e-10L,"Integrated SPINAS interference");
    std::cout<<"Integrated SPINAS weights, maximum difference / Born "<<integral.worst<<'\n';
}
} // namespace

int main(int argc,char** argv) try {
    check(argc==3,"Supply the model directory and test data");
    std::cout<<std::setprecision(12);
    verify(hepcat::model(argv[1],1,"SM",4),argv[2]);
    return 0;
} catch(const std::exception& error) {
    std::cerr<<error.what()<<'\n';
    return 1;
}
