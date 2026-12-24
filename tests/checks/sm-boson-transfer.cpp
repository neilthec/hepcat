// Run with models for an on-shell photon check or with models PAIR FIELD
// to emit all physical interferences for an independent point comparison.
#include "sm_boson_pair_event.hpp"
#ifdef CHECK_SPINAS_BOSON_TRANSFER
#include "boson_pair.hpp"
#endif
#include <iomanip>
#include <iostream>
#include <stdexcept>

using namespace hepcat;
using namespace hepcat::sm_loop;
namespace {
using R=long double;
using sums=std::array<R,9>;
void require(bool condition,const std::string& reason) {
    if (!condition) throw std::runtime_error(reason);
}
std::vector<int> polarizations(const std::string& f) {
    if (f=="h") return {0};
    if (f=="A.+") return {-2,2};
    return {-2,0,2};
}
sums interference(const boson_pair_spin& slot) {
    const auto b=slot.ew.tree;
    const auto e=(2.L*std::conj(b))*slot.ew,g=(2.L*std::conj(b))*slot.qcd;
    return {std::norm(b),e.ir.real(),e.ir.imag(),e.finite.real(),e.finite.imag(),
            g.ir.real(),g.ir.imag(),g.finite.real(),g.finite.imag()};
}
void compare(R x,R y,R scale,const std::string& name) {
    if (!(scale>0 && std::isfinite(scale) && std::abs(x-y)<2.e-9L*scale)) {
        std::cerr<<name<<" "<<x<<" expected "<<y<<" scale "<<scale<<'\n';
        throw std::runtime_error(name);
    }
}
void check(const model& sm,const std::string& pair,const std::string& field,bool grid) {
    const auto in=model_ew_inputs(sm);
    const auto mode=boson_pair_detail::order(sm,pair,field);
    require(mode.transfer,"Expected two ordered boson labels separated by _");
    auto mass=[&](const auto& name){return boson_pair_detail::mass(sm,in,name);};
    const R a=mass(mode.first),b=mass(mode.incident()),c=mass(mode.second),d=mass(mode.scattered());
    auto fermions=[&](R m) {
        if (m==0) return std::vector<int>{mode.anti?1:-1};
        return std::vector<int>{-1,1};
    };
    const auto initial=polarizations(mode.first),final=polarizations(mode.second);
    const R average=1.L/(initial.size()*fermions(b).size());
#ifdef CHECK_SPINAS_BOSON_TRANSFER
    boson_pair_project::process kernel(sm,pair,field,in);
#else
    boson_pair kernel(sm,pair,field,in);
#endif
    for (int energy:{500,800}) for (int factor:{1,2}) {
        const R E=energy,s=E*E,z=energy==500?.4L:-.27L,scale=factor*in.mz;
#ifdef CHECK_SPINAS_BOSON_TRANSFER
        const R ea=(s+a*a-b*b)/(2*E),ec=(s+c*c-d*d)/(2*E);
        const R ki=std::sqrt((ea-a)*(ea+a)),kf=std::sqrt((ec-c)*(ec+c));
        const ldouble p[]{ea,0,0,ki},q[]{E-ea,0,0,-ki};
        const ldouble k[]{ec,kf*std::sqrt(1-z*z),0,kf*z},r[]{E-ec,-k[1],0,-k[3]};
        kernel.set_scale(scale);
        kernel.set_momenta(p,q,k,r);
        const auto& event=kernel.result();
#else
        const auto event=kernel.evaluate(s,z,scale);
#endif
        sums sum{};
        auto write=[&](const sums& x,int i,int j,int k,int l) {
            if (!grid) return;
            std::cout<<"grid\t"<<pair<<'\t'<<field<<'\t'<<energy<<'\t'<<z<<'\t'<<scale
                     <<'\t'<<i<<'\t'<<j<<'\t'<<k<<'\t'<<l;
            for (auto v:x) std::cout<<'\t'<<v;
            std::cout<<'\n';
        };
        for (int i:initial) for (int j:fermions(b)) for (int k:final) for (int l:fermions(d)) {
#ifdef CHECK_SPINAS_BOSON_TRANSFER
            const auto slot=kernel.amp(i,j,k,l);
#else
            const auto slot=event.helicity(i,k,j,l);
#endif
            const auto x=interference(slot);
            for (unsigned n=0;n<x.size();++n) {
                require(std::isfinite(x[n]),"Nonfinite interference");
                sum[n]+=average*x[n];
            }
            write(x,i,j,k,l);
        }
        R linear=0;
        for (const auto& entry:event.linear) {
            const auto& x=entry.second;
            compare(std::abs(x.ew.uv)+std::abs(x.qcd.uv),0,std::sqrt(sum[0]),"UV cancellation");
            linear+=average*std::norm(x.ew.tree);
        }
        compare(linear,sum[0],sum[0],"Polarization average");
        if (pair=="A_A") {
            const R pi=std::acos(-1.L),charge=sm.particle(field).color==1?1.L:
                (sm.particle(field).pdg%2?1.L/3:2.L/3);
            const R m2=b*b,u=(s-m2)/2,v=u-u*u/s*(1-z);
            const R t=m2*(1/u-1/v);
            const R expected=2*std::pow(4*pi*in.alpha*charge*charge,2)*(u/v+v/u+2*t+t*t);
            compare(sum[0],expected,expected,"Massive Compton tree");
        }
#ifdef CHECK_SPINAS_BOSON_TRANSFER
        compare(kernel.amp2(),sum[0],sum[0],"SPINAS spin average");
        for (bool strong:{false,true}) {
            const auto x=kernel.interference(strong);
            const unsigned o=strong?5:1;
            compare(x.ir.real(),sum[o],sum[0],"SPINAS infrared interference");
            compare(x.ir.imag(),sum[o+1],sum[0],"SPINAS imaginary pole");
            compare(x.finite.real(),sum[o+2],sum[0],"SPINAS finite interference");
            compare(x.finite.imag(),sum[o+3],sum[0],"SPINAS imaginary interference");
        }
#endif
        write(sum,0,0,0,0);
        if (!grid) break;
    }
}
}
int main(int argc,char** argv) try {
    require(argc==2 || argc==4,"Usage: test_sm_boson_transfer models [A_A field]");
    const model sm(argv[1],1,"SM",4);
    std::cout<<std::setprecision(18);
    if (argc==4) check(sm,argv[2],argv[3],true);
    else {
        check(sm,"A_A","e",false);
        check(sm,"A_A","T",false);
        std::cout<<"Compton checks passed\n";
    }
} catch (const std::exception& ex) {std::cerr<<ex.what()<<'\n';return 1;}
