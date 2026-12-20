// Massless incoming lepton benchmark only. The model-mass tests are
// independent of this choice and do not call the MS-bar integrator.
#include "sm_charged_pair.hpp"
#include "model.hpp"
#include "sm-pair-grid.hpp"
#include <algorithm>
#include <fstream>
#include <iostream>
#include <iomanip>
#include <sstream>
#include <stdexcept>

using namespace hepcat;
using namespace hepcat::sm_loop;
namespace {
using R=long double;
void check(R a,R b,R tolerance,const char* name) {
    if (!(std::abs(a-b)<=tolerance*std::abs(b))) {
        std::cerr<<std::setprecision(16)<<name<<" got "<<a<<" expected "<<b<<'\n';
        throw std::runtime_error(name);
    }
}
template<class Function> void rows(const std::string& path,Function test) {
    std::ifstream file(path);
    std::string row;
    std::getline(file,row);
    int count=0;
    while(std::getline(file,row)) {
        std::replace(row.begin(),row.end(),',',' ');
        std::istringstream in(row);
        std::string name;
        R energy;
        in>>name>>energy;
        test(in,energy*energy);
        if (name!="et" || !in) throw std::runtime_error("Invalid row in "+path);
        ++count;
    }
    if (count!=6) throw std::runtime_error("Missing rows in "+path);
}
} // namespace
int main(int argc,char** argv) try {
    if (argc!=3) return 2;
    const model sm(argv[1],1,"SM",4);
    const auto f=sew_massive_pair(sm,"e","t");
    ew_inputs input;
    input.masses.fill(0);
    input.masses[0]=173;
    input.mw=80.419L;
    const auto data=std::string(argv[2])+"/";
    R maxpole=0,maxvirt=0,maxhard=0,maxsub=0;
    std::cout<<std::setprecision(13);
    rows(data+"rates.csv",[&](auto& row,R s) {
        R mu,B,a,b,c;
        charged_pair_options opt;
        row>>mu>>opt.order>>B>>a>>b>>c;
        auto in=input;
        in.scale=mu;
        const auto rate=integrate_charged_pair(f,sm,s,in,opt);
        check(rate.born,B,2.e-12L,"Born");
        check(rate.virt.double_pole,a,1.e-10L,"virtual double pole");
        check(rate.virt.single_pole,b,1.e-10L,"virtual single pole");
        check(rate.virt.finite,c,1.e-9L,"virtual finite");
        maxvirt=std::max(maxvirt,std::abs(rate.virt.finite/c-1));
        const auto v=rate.virt,r=rate.real;
        maxpole=std::max({maxpole,std::abs(v.double_pole+r.double_pole)/B,
                          std::abs(v.single_pole+r.single_pole)/B});
        if (maxpole>2.e-12L || rate.born_error>2.e-12L*B) throw std::runtime_error("Uncancelled pole or Born mismatch");
        std::cout<<std::sqrt(s)<<" "<<opt.order<<" "<<rate.inclusive*389379338.L<<" pb\n";
        if (opt.order!=64) return;
        in.scale*=2;
        opt.current.cutoff_fraction=.17L;
        check(integrate_charged_pair(f,sm,s,in,opt).inclusive,rate.inclusive,1.e-10L,"mu and soft split");
        opt.factorization_scale=2*std::sqrt(s);
        const auto shifted=integrate_charged_pair(f,sm,s,in,opt);
        check(shifted.inclusive,rate.inclusive-std::log(4.L)*rate.counterterm.single_pole,
              1.e-10L,"factorization scale");
    });
    rows(data+"hard.csv",[&](auto& row,R s) {
        unsigned order,nphi;
        row>>order>>nphi;
        const auto p=grid::hard(make_pair_photon(f,sm,s,input),order,nphi);
        for (auto x:{p.total,p.initial,p.final,p.interference}) {
            R ref;
            row>>ref;
            check(x,ref,1.e-10L,"resolved MadGraph");
            maxhard=std::max(maxhard,std::abs(x/ref-1));
        }
    });
    rows(data+"subtracted.csv",[&](auto& row,R s) {
        unsigned order,nz,nphi;
        row>>order>>nz>>nphi;
        charged_pair_options opt;
        opt.order=order;
        const auto p=integrate_charged_pair(f,sm,s,input,opt);
        for (auto x:{-2*p.final.single_pole,-2*p.interference.single_pole,p.final_remainder,p.interference_remainder}) {
            R ref;
            row>>ref;
            check(x,ref,1.e-8L,"subtracted MadGraph");
            maxsub=std::max(maxsub,std::abs(x/ref-1));
        }
    });
    std::cout<<"Max relative virtual "<<maxvirt<<", resolved "<<maxhard
             <<", subtracted "<<maxsub<<", poles/Born "<<maxpole<<'\n';
    bool rejected=false;
    try {integrate_charged_pair(f,sm,250000,model_ew_inputs(sm));}
    catch(const std::invalid_argument&){rejected=true;}
    if (!rejected) throw std::runtime_error("Massive model in massless benchmark");
    return 0;
} catch(const std::exception& e) {
    std::cerr<<e.what()<<'\n';
    return 1;
}
