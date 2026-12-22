// Independent, validation-only matrix element from a standalone MadGraph
// gg -> ggg export. Compare event by event and integrate on its own seeds.
#include "gluon_jets.hpp"
#include <dlfcn.h>
#include <iostream>
#include <iomanip>
#include <string>
#include <algorithm>
using namespace hepcat::sm_loop::gluon_jets;

int main(int argc,char** argv) try {
    if (argc!=7 && argc!=11 && argc!=13)
        throw std::invalid_argument("Supply library, energy, cut, draws, seed, model g_s and optionally soft, collinear, radius, scale, then subleading fraction and jet counting flag");
    auto lib=dlopen(argv[1],RTLD_NOW);
    if (!lib) throw std::runtime_error(dlerror());
    const auto init=reinterpret_cast<void(*)()>(dlsym(lib,"init"));
    const auto smatrix=reinterpret_cast<void(*)(double*,double*)>(dlsym(lib,"real5g"));
    if (!init || !smatrix) throw std::runtime_error("Missing MG5 routines");
    init();
    const real E=std::stold(argv[2]),c=std::stold(argv[3]),gs=std::stold(argv[6]);
    settings s{E,c,gs*gs/(4*pi),91.29214308315318L,91.29214308315318L};
    if (argc>=11) {
        s.soft=std::stold(argv[7]);
        s.collinear=std::stold(argv[8]);
        s.radius=std::stold(argv[9]);
        s.mu_r=s.mu_f=std::stold(argv[10]);
    }
    if (argc==13) {
        s.second_jet_fraction=std::stold(argv[11]);
        if (std::string(argv[12])!="0" && std::string(argv[12])!="1")
            throw std::invalid_argument("Expected jet counting flag 0 or 1");
        s.count_jets=std::string(argv[12])=="1";
    }
    s.check();
    const auto integrated=mean_counterterm(s);
    if (!(std::abs(integrated-mean_counterterm(s,64))<1.e-8L*mean_born(s)))
        throw std::runtime_error("Jet counterterm did not converge");
    std::cout<<std::setprecision(17)<<"Integrated "<<s.born_weight()*mean_born(s)
             <<" "<<s.born_weight()*integrated<<std::endl;
    unsigned n=0;
    real peak=0;
    const auto reference=[&](const settings& x,const event& p,const invariants& m){
        double lab[20];
        for(int i=0;i<5;++i) for(int j=0;j<4;++j) lab[4*i+j]=p[i][j]*E/2;
        double raw;
        smatrix(lab,&raw);
        const auto mg=6*E*E*raw; // IDEN includes 3!
        const auto tree=five_gluons(x.alpha_s,m);
        const auto relative=std::abs(mg-tree)/tree;
        if (!(relative<1.e-6L)) throw std::runtime_error("5-gluon tree mismatch "+std::to_string(relative));
        peak=std::max(peak,relative);
        ++n;
        return mg;
    };
    const auto r=sample(s,std::stoul(argv[4]),std::stoul(argv[5]),reference);
    if (!n) throw std::runtime_error("Empty sample");
    std::cout<<std::setprecision(17)<<"MadGraph "<<n<<" "<<peak<<" "<<r.value<<" "<<r.error<<std::endl;
} catch(const std::exception& x) {
    std::cerr<<x.what()<<std::endl;
    return 1;
}
