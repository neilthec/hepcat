#include "sm-pair-weak-check.hpp"
#include "sm_pair_nlo.hpp"

namespace {
constexpr R pb=389379338.L;
using key=std::pair<std::string,R>;
struct weak_ref {R born,open,closed,weak,pole;};
struct photon_ref {R cut,mu,born,d,virt_pole,real_pole,virt,soft,hard,real,total;};

template<class T> const T& best(const std::map<int,T>& data,int min_order) {
    require(data.size()>=2 && data.rbegin()->first>=min_order,"Missing high-order reference");
    return data.rbegin()->second;
}

void rates(const model& sm,const std::string& weakdir,const std::string& photondir) {
    const auto in=model_ew_inputs(sm);
    std::map<key,std::map<int,weak_ref>> weak;
    std::map<key,std::map<int,photon_ref>> photon;
    rows(weakdir+"/rates.csv",[&](auto& row,const auto& line){
        std::string f;
        R E;
        int n;
        weak_ref x{};
        row>>f>>E>>n>>x.born>>x.open>>x.closed>>x.weak>>x.pole;
        require(bool(row) && x.born>0 && std::abs(x.open+x.closed-x.weak)<1.e-12L*x.born &&
                std::abs(x.pole)<1.e-10L*x.born && weak[{f,E}].emplace(n,x).second,line);
    });
    rows(photondir+"/rates.csv",[&](auto& row,const auto& line){
        std::string channel;
        R E;
        int n;
        photon_ref x{};
        row>>channel>>E>>x.cut>>x.mu>>n>>x.born>>x.d>>x.virt_pole>>x.real_pole
            >>x.virt>>x.soft>>x.hard>>x.real>>x.total;
        require(bool(row) && x.born>0 && channel.at(0)=='e' &&
                std::abs(x.mu-in.scale)<1.e-10L &&
                std::abs(x.virt+x.real+x.born-x.total)<1.e-11L*x.born &&
                std::abs(x.d)+std::abs(x.virt_pole+x.real_pole)<1.e-8L*x.born &&
                photon[{channel.substr(1),E}].emplace(n,x).second,line);
    });
    require(weak.size()==9 && photon.size()==9,"Expected nine matched integrations");
    error born,pole,weak_term,virtual_term,real_term,total,convergence,soft;
    std::cout<<"channel GeV min_mass Born_pb photonic_virtual_pb real_pb weak_pb EW_pb "
                "reference_pb delta_pb single_pole_residual_pb\n";
    for (std::string f:{"t","b","m"}) {
        const weak_pair p(sm,"e",f,in);
        for (int E:{400,500,750}) {
            const auto& w=best(weak.at({f,E}),64);
            const auto& g=best(photon.at({f,E}),40);
            const R cut=f=="t"?0:200;
            const R s=R(E)*E;
            const auto k=p.kinematics(s);
            const R minimum=std::max(cut,2*k.m);
            require(g.cut==minimum,"Inconsistent radiative event selection");
            const auto name=f+std::to_string(E);
            const auto x=integrate_pair_nlo(p,s,48,cut);
            const auto y=integrate_pair_nlo(p,s,24,cut);
            const auto ref=g.total+w.weak;
            born.add(pb*x.born,g.born,g.born,1.e-11L,name);
            born.add(pb*x.born,w.born,w.born,1.e-11L,name);
            weak_term.add(pb*x.weak,w.weak,w.born,2.e-9L,name);
            virtual_term.add(pb*x.photonic.finite,g.virt,g.born,2.e-9L,name);
            real_term.add(pb*x.real.finite,g.real,g.born,2.e-9L,name);
            pole.add(pb*x.virt.single_pole,g.virt_pole,g.born,1.e-9L,name);
            pole.add(pb*x.real.single_pole,g.real_pole,g.born,1.e-9L,name);
            soft.add(x.virt.single_pole+x.real.single_pole,0,x.born,1.e-10L,name);
            soft.add(x.virt.double_pole+x.real.double_pole,0,x.born,1.e-10L,name);
            convergence.add(x.inclusive,y.inclusive,x.born,2.e-8L,name);
            total.add(pb*x.inclusive,ref,ref,2.e-9L,name);
            std::cout<<"e"<<f<<" "<<E<<" "<<minimum<<" "<<pb*x.born<<" "<<pb*x.photonic.finite
                     <<" "<<pb*x.real.finite<<" "<<pb*x.weak<<" "<<pb*x.inclusive<<" "<<ref
                     <<" "<<pb*x.inclusive-ref<<" "<<pb*(x.virt.single_pole+x.real.single_pole)<<std::endl;
        }
    }
    std::cout<<"Nine EW rates. Largest differences / Born for Born, weak, photon virtual, real, "
                "pole coefficients "<<born.worst<<" "<<weak_term.worst<<" "<<virtual_term.worst
             <<" "<<real_term.worst<<" "<<pole.worst<<"\n"
             <<"Largest residual / Born "<<soft.worst<<", 24 vs 48 / Born "<<convergence.worst
             <<", relative NLO rate discrepancy "<<total.worst<<std::endl;
}

void checks(const model& sm) {
    const auto in=model_ew_inputs(sm);
    auto high=in;
    high.scale*=2;
    error scale,stable;
    for (std::string f:{"t","b","m"}) {
        const weak_pair p(sm,"e",f,in),q(sm,"e",f,high);
        const R min=f=="t"?0:200;
        const auto x=integrate_pair_nlo(p,250000,32,min),y=integrate_pair_nlo(q,250000,32,min);
        scale.add(x.inclusive,y.inclusive,x.born,2.e-9L,"Scale "+f);
        for (auto member:{&pair_nlo_rate::virt,&pair_nlo_rate::real})
            scale.add((y.*member).finite-(x.*member).finite,
                      std::log(4.L)*(x.*member).single_pole,x.born,2.e-9L,"Scale "+f);
        // Raise the cut. A real square is positive and its soft pole
        // does not depend on the upper photon energy.
        const auto k=p.kinematics(250000);
        const auto less=integrate_pair_radiation(k,in.scale,32,425);
        require(less.real.finite<x.real.finite,"Increasing mass cut increased radiation");
        stable.add(less.real.single_pole,x.real.single_pole,x.born,1.e-13L,"Cut "+f);
        for (R bad:{-1.L,500.L,501.L}) {
            bool rejected=false;
            try {integrate_pair_nlo(p,k.s,32,bad);} catch(const std::invalid_argument&){rejected=true;}
            require(rejected,"Invalid minimum mass");
        }
        if (f!="t") for (R bad:{0.L,in.mz,in.mh}) {
            bool rejected=false;
            try {integrate_pair_nlo(p,k.s,32,bad);} catch(const std::domain_error&){rejected=true;}
            require(rejected,"Unprotected return to a zero-width pole");
        }
    }
    std::cout<<"Scale and cut tests passed. Largest scale residual / Born "<<scale.worst
             <<", change of soft pole / Born "<<stable.worst<<"\n";
}
}
int main(int argc,char** argv) try {
    require(argc==4,"Supply models, weak and photonic references");
    const model sm(argv[1],1,"SM",4);
    std::cout<<std::setprecision(15);
    rates(sm,argv[2],argv[3]);
    checks(sm);
    return 0;
} catch (const std::exception& e) {
    std::cerr<<e.what()<<"\n";
    return 1;
}
