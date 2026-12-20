// CTest supplies the constructive model directory.
#include "model.hpp"
#include "sm_massive_current.hpp"

#include <cmath>
#include <iostream>
#include <stdexcept>

using namespace hepcat;
using namespace hepcat::sm_loop;
namespace {
using R=long double;
using C=std::complex<R>;
void check(bool ok,const char* what) {
    if (!ok) throw std::runtime_error(what);
}
R largest=0;
void compare(C a,C b,const char* what) {
    const auto diff=std::abs(a-b)/std::max(1.L,std::max(std::abs(a),std::abs(b)));
    if (!(diff<3.e-10L)) {
        std::cerr<<a<<" vs "<<b<<" error "<<diff<<'\n';
        throw std::runtime_error(what);
    }
    largest=std::max(largest,diff);
}
void scale(const ct_value& x,const ct_value& y) {
    compare(x.tree,y.tree,"Scale change in tree");
    compare(x.uv,y.uv,"Scale change in UV");
    compare(x.ir,y.ir,"Scale change in IR");
    compare(x.finite+std::log(4.L)*(x.uv+x.ir),y.finite,"Wrong scale dependence");
}
void scan(const model& sm,const std::string& name,const std::string& boson,ew_inputs in) {
    const auto f=sew_massive_exchange(sm,name,boson);
    check(f.left.counterterm.mathematica().find(boson=="Z"?"DeltaAZ":"DeltaZA")!=std::string::npos,
          "Missing electroweak mixing");
    check(f.left.vertex.mathematica().find("LoopS")!=std::string::npos,"Missing transfer");
    auto twice=in;
    twice.scale*=2;
    for (R energy:{400,500,750}) {
        const auto s=energy*energy;
        const auto x=evaluate_massive_exchange(f,sm,s,in);
        const auto y=evaluate_massive_exchange(f,sm,s,twice);
        check(x.born>0 && x.helicities.size()==4,"Expected a transverse current and four spin pairs");
        scale(x.left.primary,y.left.primary);
        scale(x.right.primary,y.right.primary);
        scale(x.left.momentum,y.left.momentum);
        scale(x.right.momentum,y.right.momentum);
        compare(x.left.momentum.uv,0,"Ultraviolet pole in momentum insertion");
        compare(x.left.momentum.finite,x.right.momentum.finite,"Unexpected axial momentum insertion");
        R born=0,pole=0,finite=0;
        for (const auto& row:x.helicities) {
            const auto& t=row.amplitude;
            born+=row.weight*std::norm(t.tree);
            pole+=2*row.weight*std::real(std::conj(t.tree)*t.ir);
            finite+=2*row.weight*std::real(std::conj(t.tree)*t.finite);
        }
        compare(born,x.born,"Helicity sum of Born");
        compare(pole,x.single_pole,"Helicity sum of pole");
        compare(finite,x.finite,"Helicity sum of finite term");

        const auto& photon=*f.photon;
        const auto a=evaluate_massive_photon_at(photon,sm,s,in);
        const auto b=evaluate_massive_photon_at(photon,sm,s,in,.43L);
        compare(a.born,x.born,"Radiative current normalization");
        compare(a.real.finite,b.real.finite,"Photon partition dependence");
        compare(a.real.single_pole,-a.single_pole,"Diagonal IR cancellation");
        // A photon exchange carries an additional external-field pole,
        // removed by the photon two-point insertion in the full process.
        if (boson=="Z") compare(a.real.single_pole,-pole,"Z exchange IR cancellation");
        check(radiative_square_at(photon,sm,s,in,s/10,s/10)>0,"Expected a positive real square");
    }
}
void resonance(const model& sm,const std::string& name,ew_inputs in) {
    const auto f=sew_massive_exchange(sm,name,"Z");
    const auto x=evaluate_massive_exchange(f,sm,in.mz*in.mz,in);
    const auto d=evaluate_massive_current(sew_massive_current(sm,name,"Z"),sm,in);
    for (int i=0;i<4;++i) {
        const auto& a=x.helicities.at(i).amplitude;
        const auto& b=d.helicities.at(i).amplitude;
        compare(a.tree,b.tree,"Tree at the pole");
        compare(a.uv,0,"UV cancellation at the Z pole");
        compare(a.ir,b.ir,"IR at the pole");
        compare(a.finite,b.finite,"Z pole limit");
    }
}
template<class F>
void reject(F invalid) {
    try {invalid();} catch(const std::invalid_argument&) {return;}
    throw std::runtime_error("Invalid exchange input accepted");
}
}

int main(int argc,char** argv) try {
    check(argc==2,"Supply the model directory");
    const model sm(argv[1],1,"SM",4);
    ew_inputs in;
    in.mw=80.419L;
    in.masses.fill(0);
    in.masses[0]=173;
    for (const std::string field:{"t","b","m"}) {
        in.masses[1]=field=="b"?4.7L:0;
        in.masses[7]=field=="m"?.105L:0;
        scan(sm,field,"A.+",in);
        scan(sm,field,"Z",in);
        if (field!="t") resonance(sm,field,in);
    }
    const auto top=sew_massive_exchange(sm,"t","Z");
    reject([&]{evaluate_massive_exchange(top,sm,4*173*173,in);});
    reject([&]{evaluate_massive_exchange(top,sm,-40000,in);});
    reject([&]{evaluate_massive_current(top,sm,in);});
    reject([&]{evaluate_massive_exchange(sew_massive_current(sm,"m","Z"),sm,40000,in);});
    reject([&]{sew_massive_exchange(sm,"b","h");});
    reject([&]{sew_massive_exchange(sm,"ne","A.+");});
    std::cout<<"18 exchanged currents and two Z pole limits. Maximum scaled discrepancy "
             <<largest<<'\n';
} catch(const std::exception& e) {
    std::cerr<<e.what()<<'\n';
    return 1;
}
