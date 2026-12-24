// test_sm_pair_exchange models tests/checks
#ifdef CHECK_SPINAS_EXCHANGE_PAIR
#include "exchange_pair.hpp"
#endif
#include "sm_pair_exchange.hpp"
#include "sm_massive_exchange.hpp"
#include "model.hpp"
#include "validation_numeric.hpp"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <iomanip>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <tuple>

using namespace hepcat;
using namespace hepcat::sm_loop;
namespace {
using R=long double;
using C=std::complex<R>;
using std::string;
using spin=std::array<int,4>;
using point=std::tuple<string,string,R,R,R>;
const spin physical{-1,1,-1,1};
R worst=0;
void require(bool ok,const string& reason) {
    if (!ok) throw std::runtime_error(reason);
}
void compare(C x,C y,R scale,const string& name) {
    const R error=std::abs(x-y)/scale;
    if (!(scale>0 && error<3.e-10L)) {
        std::cerr<<name<<" computed "<<x<<" expected "<<y<<" scaled "<<error<<'\n';
        throw std::runtime_error(name);
    }
    worst=std::max(worst,error);
}

// Use the actual spacelike transfer of the two-point moments as a
// witness. For neither neutrino pairing can it be a photon pole.
void no_transfer_pole(const exchange_pair_expression& x) {
    Algebra a;
    const auto loop=validation_detail::import_expression(a,x.exchange);
    const auto born=validation_detail::import_expression(a,x.exchange_born);
    std::map<Id,bool> memo;
    std::set<Id> transfers,denominators;
    auto visit=[&](auto& self,Id i)->bool {
        if (auto it=memo.find(i);it!=memo.end()) return it->second;
        const auto& n=a.node(i);
        bool angle=n.head=="LoopCosTheta";
        for (Id j:n.args) angle=self(self,j) || angle;
        if ((n.head=="LoopB0" || n.head=="LoopB1" || n.head=="LoopB2") &&
            memo.at(n.args.at(0))) transfers.insert(n.args.front());
        mpq_class exponent;
        if (n.head=="Power" && a.number(n.args[1],exponent) && exponent<0)
            denominators.insert(n.args.front());
        return memo[i]=angle;
    };
    visit(visit,loop);
    visit(visit,born);
    require(!transfers.empty(),"No crossed transfer found in the loop");
    auto factors=[&](auto& self,Id i)->void {
        require(!transfers.count(i),"Unexpected inverse transfer on a massive link");
        const auto& n=a.node(i);
        if (n.head=="Times") for (Id j:n.args) self(self,j);
        if (n.head=="Power") self(self,n.args.front());
    };
    for (Id i:denominators) factors(factors,i);
}

struct samples {
    const model& sm;
    bool charged;
    std::map<point,exchange_pair_result> events;
    std::map<std::pair<string,string>,R> errors;
    void check(const string& path,bool madloop,bool sum,const string& channel="") {
        const bool inverse=!channel.empty();
        std::ifstream table(path);
        string line;
        require(bool(std::getline(table,line)),"Missing reference "+path);
        std::set<std::pair<point,spin>> seen;
        while (std::getline(table,line)) {
            std::replace(line.begin(),line.end(),',',' ');
            std::istringstream row(line);
            string b,f,extra;
            R E,z,mu,B,ir,ii,re,im;
            spin h{};
            row>>b>>f>>E>>z>>mu;
            if (!sum) for (int& i:h) row>>i;
            row>>B>>ir>>ii>>re>>im;
            require(row && !(row>>extra),"Missing or extra fields in "+line);
            const point key{b,f,E,z,mu};
            require(seen.emplace(key,h).second,"Repeated row in "+path);
            if (inverse) {
                const bool partner=f=="n"+b;
                require((channel=="all" || (channel=="partners")==partner) &&
                        (sum || (h[2]==-1 && h[3]==1)),"Incorrect neutrino pairing or spin");
                worst=0;
            } else require((charged?b=="n"+f:b==f) && (sum || (h[0]==-1 && h[1]==1)) &&
                    (sum || charged || h==physical),"Incorrect lepton pairing or spin");
            auto [it,fresh]=events.try_emplace(key);
            if (fresh) {
                auto in=model_ew_inputs(sm);
                require((E==500 && std::abs(z-.4L)<1.e-14L) ||
                        (E==800 && std::abs(z+.27L)<1.e-14L),"Unexpected kinematics");
                require(std::abs(mu/in.mz-1)<1.e-14L || std::abs(mu/in.mz-2)<1.e-14L,"Unexpected scale");
                in.scale=mu;
#ifdef CHECK_SPINAS_EXCHANGE_PAIR
                exchange_pair_project::process p(sm,b,f,in);
                const ldouble e=E/2,r=std::sqrt(e*e-p.mass()*p.mass()),x=r*std::sqrt(1-z*z);
                const ldouble t=std::sqrt(e*e-p.beam_mass()*p.beam_mass());
                const ldouble u[]{e,0,0,t},v[]{e,0,0,-t},q[]{e,x,0,r*z},k[]{e,-x,0,-r*z};
                p.set_momenta(u,v,q,k);
                it->second=p.result();
#else
                it->second=exchange_pair(sm,b,f,in).evaluate(E*E,z);
#endif
            }
            const auto& p=it->second;
            const auto a=p.helicity(sum?physical:h);
            const auto v=sum?p.virt:madloop?(2*a.born)*a.loop:a.loop;
            const auto tree=sum?p.born:madloop?a.born*a.born:a.born;
            const R norm=madloop?p.born:std::sqrt(p.born);
            compare(tree,B,norm,"Born");
            compare(v.uv,0,norm,"UV");
            compare(v.ir,{ir,ii},norm,"IR");
            compare(v.finite,{re,im},norm,"Virtual");
            if (inverse) errors[{b,f}]=std::max(errors[{b,f}],worst);
            for (unsigned i=0;i<16;++i) if (inverse?i%4!=1:i/4!=1 || (!charged && i!=5)) {
                const auto& inactive=p.amplitudes[i];
                require(inactive.born==0 && inactive.loop.finite==C{},"Inactive chirality");
            }
        }
        if (inverse) {
            const unsigned count=channel=="all"?9:channel=="partners"?3:6;
            require(seen.size()==count*(sum?4:16) && events.size()==36,"Missing points in "+path);
            return;
        }
        require(seen.size()==(sum || !charged?12:48) && events.size()==12,"Missing points in "+path);
        for (string beam:{"ne","nm","nl"}) {
            unsigned count=0;
            for (const auto& [k,v]:events) if (std::get<0>(k)==beam) ++count;
            require(count==4,"Missing species "+beam);
        }
    }
};
} // namespace

int main(int argc,char** argv) try {
    const bool inverse=argc==4 && string(argv[3])=="--neutrino-final";
    require(argc==3 || inverse,"Pass models and test tables [--neutrino-final]");
    const model sm(argv[1],1,"SM",4);
    const string directory=argv[2];
    if (inverse) {
        samples test{sm,true,{},{}};
        test.check(directory+"/reference.csv",false,false,"all");
        for (string channel:{"direct","partners"}) {
            const auto prefix=directory+"/"+channel;
            test.check(prefix+"-helicity.csv",true,false,channel);
            test.check(prefix+"-averaged.csv",true,true,channel);
        }
        std::cout<<"process\tstatus\tmax_scaled_error\tfixed_spin_count\taverage_count\n";
        for (string b:{"e","m","l"}) for (string f:{"ne","nm","nl"}) {
            const auto error=test.errors.at({b,f});
            require(error<2.e-10L,"Excessive inverse error");
            std::cout<<b<<" "<<sm.antiparticle(b)<<" -> "<<f<<" "<<sm.antiparticle(f)
                     <<"\tcompared\t"<<std::setprecision(17)<<error<<"\t16\t4\n";
        }
        return 0;
    }
    samples suite{sm,false,{},{}};
    suite.check(directory+"/exchange-pair-reference/neutrino.csv",false,false);
    suite.check(directory+"/exchange-pair-madloop/neutrino-helicity.csv",true,false);
    suite.check(directory+"/exchange-pair-madloop/neutrino-averaged.csv",true,true);
    samples leptons{sm,true,{},{}};
    leptons.check(directory+"/exchange-pair-reference/charged.csv",false,false);
    leptons.check(directory+"/exchange-pair-madloop/charged-helicity.csv",true,false);
    leptons.check(directory+"/exchange-pair-madloop/charged-averaged.csv",true,true);
    const auto in=model_ew_inputs(sm);
    const R pi=std::acos(-1.L);
    for (const auto& [k,p]:leptons.events) {
        const auto& [beam,f,E,z,mu]=k;
        const auto values=validation::model_parameters(sm);
        const R m=values.at(sm.particle(f).mass).real();
        const R beta=std::sqrt(1-4*m*m/(E*E));
        const C cusp=in.alpha/(4*pi)*((1+beta*beta)/beta*C(2*std::acosh(E/(2*m)),-pi)-2.L);
        for (unsigned i=4;i<8;++i) {
            const auto& h=p.amplitudes[i];
            compare(h.loop.ir,cusp*h.born,std::sqrt(p.born),"Charged soft pole");
        }
    }
    const R s=250000,z=.4L,t=(z-1)*s/2;
    const R cw=in.mw/in.mz,M=in.mz*in.mz;
    const R g2=std::acos(-1.L)*in.alpha/(cw*cw*(1-cw*cw));
    const auto x=sew_exchange_pair(sm,"ne","ne",physical);
    no_transfer_pole(x);
    no_transfer_pole(sew_exchange_pair(sm,"ne","e",{-1,1,-1,-1}));
    // Check the continuation exactly at t=0, including the coefficient
    // not accessible from a difference of the two projections there.
    const exchange_detail::massive_link<R> link{0,2,7,3};
    compare(link.born(),-2.75L,1,"Zero-transfer Born");
    compare(link.mass_variation(),1.L,1,"Zero-transfer mass variation");
    compare(link.insertion(3,5),.75L,1,"Zero-transfer insertion");
    auto value=[&](const amp_expression& a){return evaluate_pair_nlo_expression(a,sm,in,s,z).finite;};
    compare(value(x.direct_born),-g2*s*(1+z)/(s-M),1,"Direct Born");
    compare(value(x.exchange_born),-g2*s*(1+z)/(t-M),1,"Exchange Born");
    compare(value(x.direct)+value(x.exchange),value(x.loop),1,"Coherent loop");
    require(sew_exchange_pair(sm,"ne","ne",{1,1,-1,1}).loop.plain_text()=="0","Sterile amplitude");
    auto reject=[](auto run) {
        try {run();} catch (const std::invalid_argument&) {return;}
        throw std::runtime_error("Invalid input accepted");
    };
    reject([&]{sew_exchange_pair(sm,"ne","nm",physical);});
    reject([&]{sew_exchange_pair(sm,"ne","m",physical);});
    reject([&]{sew_exchange_pair(sm,"nm","u",physical);});
    reject([&]{sew_exchange_pair(sm,"e","e",physical);});
    reject([&]{sew_neutral_pair(sm,"ne","ne",physical);});
    reject([&]{sew_pair_weak(sm,"ne","e",physical);});
    std::cout<<"60 signed amplitudes, 60 MadLoop spin projections and 24 sums, "
             <<"maximum scaled discrepancy "<<worst<<'\n';
} catch (const std::exception& e) {
    std::cerr<<e.what()<<'\n';
    return 1;
}
