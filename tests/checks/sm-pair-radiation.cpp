// Physical incident mass. All inputs, including the Yukawa masses,
// come from model 1. The separate massless benchmark is unnecessary here.
#include "sm_pair_radiation.hpp"
#include "sm-pair-grid.hpp"
#include <algorithm>
#include <fstream>
#include <sstream>
#include "model.hpp"
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>

using namespace hepcat;
using namespace hepcat::sm_loop;
namespace {
using R=long double;
constexpr R pi=3.141592653589793238462643383279502884L;
void close(R x,R y,const char* label,R tolerance=2.e-9L) {
    if (!(std::abs(x-y)<=tolerance*std::abs(y))) {
        std::cerr<<std::setprecision(16)<<label<<" got "<<x<<" expected "<<y<<'\n';
        throw std::runtime_error(label);
    }
}

// Direct fixed-angle soft integral, keeping the polar and azimuthal
// epsilon weights instead of rotating the two axes as in the library.
void check_soft(const two_mass_evaluator& k,R mu,const pair_radiation_rate& result) {
    const R s=k.s,ra=4*k.beam_mass*k.beam_mass/s;
    const R a=std::sqrt(1-ra),b=std::sqrt(1-4*k.m*k.m/s);
    const auto nodes=loop_sewing::integral::unit_rule(24);
    R pole[3]{},finite[3]{};
    for (auto [q,w]:nodes) {
        const R u=2*q-1,scale=w*k.born(u)*b/(16*pi*pi*pi*s*a);
        for (int panel=-8;panel<8;++panel) for (auto [r,wr]:nodes) {
            const R y=4*(panel+r),z=std::tanh(y),t=1/std::cosh(y);
            const R ie=k.beam_charge*a/(ra+a*a*t*t);
            for (auto [p,wp]:nodes) for (int sign:{-1,1}) {
                const R phi=pi/2*p*p*p*p,trans=sign*std::sqrt(1-u*u)*std::cos(phi);
                const R c=u*z+t*trans,fe=k.final_charge*b/(1-b*b*c*c);
                const R factor=scale*t*t*4*wr*p*p*p*wp;
                const R pieces[]={ie*ie*t*t,fe*fe*(1-c*c),-2*ie*fe*t*(u*t-z*trans)};
                for (unsigned j=0;j<3;++j) {
                    pole[j]-=factor*pieces[j]/2;
                    finite[j]+=factor*pieces[j]*std::log(std::sqrt(s)*b*b*std::sin(phi)*t/mu);
                }
            }
        }
    }
    unsigned j=0;
    const auto d=result.remainder;
    const R hard[]={d.initial,d.final,d.interference};
    for (auto v:{result.initial,result.final,result.interference}) {
        close(v.single_pole,pole[j],"soft pole");
        close(v.finite-hard[j],finite[j],"angular derivative");
        ++j;
    }
}
} // namespace

int main(int argc,char** argv) try {
    if (argc<3 || argc>4) return 2;
    const model sm(argv[1],1,"SM",4);
    const auto in=model_ew_inputs(sm);
    close(in.masses[6],.0005L,"Me");
    close(in.masses[0],172.5L,"Mtp");
    close(in.mz,80.385L/std::sqrt(1-.474L*.474L),"MZ");
    close(in.alpha,.31333L*.31333L/(4*pi),"electric coupling");
    const std::string directory=std::string(argv[2])+"/";
    if (argc==4) {
        // Keep the comparison executable even when the installed virtual
        // model is not compatible. A discrepancy must report a failure.
        if (std::string(argv[3])!="--madloop") return 2;
        std::ifstream input(directory+"physical_virtual_diagnostic.csv");
        std::string line;
        std::getline(input,line);
        int n=0;
        bool ok=true;
        while (std::getline(input,line)) {
            std::replace(line.begin(),line.end(),',',' ');
            std::istringstream row(line);
            std::string name;
            R E,u,mu,threshold,born,two,one;
            int mode,status;
            if (!(row>>name>>E>>u>>mu>>mode>>threshold>>status>>born>>two>>one))
                throw std::runtime_error("Invalid MadLoop diagnostic");
            if (mode!=4 || threshold!=1.e-9L) continue;
            const auto k=make_two_mass_photon(sm,"e","t",E*E,in);
            close(k.born(u),born,"Born interference reference");
            const R pole=pair_soft_pole(k,u).total,unit=born*in.alpha/(2*pi);
            std::cout<<std::setprecision(10)<<E<<" "<<u<<" double "<<two/unit
                     <<" net single "<<(one+pole)/unit<<" in units of Born alpha/(2 pi)\n";
            ok=ok && status==120 && std::abs(two)<1.e-6L*unit && std::abs(one+pole)<1.e-6L*unit;
            ++n;
        }
        if (n!=9 || !ok) throw std::runtime_error("Massive virtual reference does not cancel the real poles");
        return 0;
    }
    std::ifstream input(directory+"physical_hard.csv");
    std::string line;
    std::getline(input,line);
    R worst=0;
    for (int E:{400,500,750}) {
        const auto k=make_two_mass_photon(sm,"e","t",E*E,in);
        if (!std::getline(input,line)) throw std::runtime_error("Missing resolved MadGraph integral");
        std::replace(line.begin(),line.end(),',',' ');
        std::istringstream row(line);
        std::string id;
        R energy;
        unsigned n,nphi;
        if (!(row>>id>>energy>>n>>nphi) || id!="et" || energy!=E)
            throw std::runtime_error("Incorrect photon reference");
        const auto hard=grid::hard(k,n,nphi,std::sqrt(1-4*k.beam_mass*k.beam_mass/k.s));
        for (auto v:{hard.total,hard.initial,hard.final,hard.interference}) {
            R ref;
            if (!(row>>ref)) throw std::runtime_error("Incomplete photon reference");
            close(v,ref,"MadGraph integral",1.e-10L);
            worst=std::max(worst,std::abs(v/ref-1));
        }
        const auto x=integrate_pair_radiation(k,in.scale,48);
        const auto y=integrate_pair_radiation(k,in.scale,64);
        const auto twice=integrate_pair_radiation(k,2*in.scale,48);
        std::cout<<std::setprecision(14)<<E<<" Born "<<x.born<<" pole "<<x.real.single_pole
                 <<" finite "<<x.real.finite<<" hard "<<x.remainder.initial<<" "
                 <<x.remainder.final<<" "<<x.remainder.interference<<'\n';
        close(x.real.finite,y.real.finite,"angular convergence");
        close(twice.real.finite,x.real.finite+2*std::log(2.L)*x.real.single_pole,"scale dependence");
        R pole=0;
        const R flux=std::sqrt((k.s-4*k.m*k.m)/(k.s-4*k.beam_mass*k.beam_mass))/(16*pi*k.s);
        for (auto [t,w]:loop_sewing::integral::unit_rule(48))
            pole+=w*flux*pair_soft_pole(k,2*t-1).total;
        close(x.real.single_pole,pole,"integrated soft pole",1.e-11L);
        if (E==500) {
            check_soft(k,in.scale,x);
            // Independent rapidity quadrature with local subtraction at
            // every angle, 16 panels from -32 to 32 and 8 azimuths.
            close(x.remainder.initial,-5.7361843989818e-11L,"incident remainder");
            close(x.remainder.final,-3.6607520825631e-12L,"final remainder");
            close(x.remainder.interference,-3.3535789009360e-12L,"mixed remainder");
        }
    }
    std::cout<<"Worst relative resolved difference "<<worst<<'\n';
    const auto b=make_two_mass_photon(sm,"e","b",250000,in);
    try {integrate_pair_radiation(b,in.scale);}
    catch(const std::domain_error&) {return 0;}
    throw std::runtime_error("Integrated across a zero-width pole");
} catch(const std::exception& e) {
    std::cerr<<e.what()<<'\n';
    return 1;
}
