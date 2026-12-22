// Dedicated test of the emitted gluon correction on an actual Born event.
#include <string>
#include <iostream>
#include <iomanip>
std::string hc_key,hc_field;
#include "gluon_beam.hpp"
extern "C" long double hc_gluon_value(const long double p[5][4]);
int main(int argc,char** argv) try {
    using namespace hepcat::sm_loop;
    using namespace massive_ir;
    if (argc!=4) throw std::invalid_argument("Supply models, incoming pair and field");
    const hepcat::model sm(argv[1],1,"SM",4);
    hc_key=argv[2]; hc_field=argv[3];
    const auto in=model_ew_inputs(sm);
    const auto order=gluon_quark_detail::order(sm,hc_key,hc_field);
    auto mass=[&](const auto& f){return boson_pair_detail::mass(sm,in,f);};
    const channel c{500,in.scale,10,{mass(order.first),mass(order.second),
       mass(order.final3()),mass(order.final4())},{},in.alpha,model_alpha_s(sm)};
    const R z=-.4L;
    const born_point k(c,z);
    const auto v=gluon_virtual(sm,c.roots,z);
    const gluon_beam g(sm,k,v);
    std::cout<<std::setprecision(12)<<"Pole "<<v.qcd_double+g.double_pole<<' '
             <<v.qcd_single+g.sum.pole<<" soft "<<g.sum.finite<<" virt "<<v.qcd_finite<<std::endl;
    const auto weight=[&](R fraction,direction n) {
        R lab[5][4];
        const auto energy=c.roots*fraction/2;
        const auto jac=k.recoil(energy,n,lab);
        return jac*square(energy/(2*pi))*hc_gluon_value(lab);
    };
    const direction d{.6L,.8L,0};
    const auto soft=weight(1.e-6L,d)/g.local(d)-1;
    std::cout<<"Soft "<<soft<<std::endl;
    if (!(std::abs(soft)<2.e-4L)) throw std::runtime_error("Soft limit failed");
    for (unsigned i:{0,1}) if ((i?hc_key.back():hc_key.front())=='G') {
        const R x=.035L,y=1.e-7L;
        const auto st=2*std::sqrt(y*(1-y)),ct=(i?-1:1)*(1-2*y);
        const auto target=3*c.alpha_s*v.born/pi+g.collinear(x);
        R avg=0;
        for (auto sign:{1,-1})
            avg+=y*(weight(x,{sign*st,0,ct})+weight(x,{0,sign*st,ct}))/4;
        std::cout<<"Beam "<<i<<" expected "<<target<<" got "<<avg<<" relative "<<avg/target-1<<std::endl;
        if (!(std::abs(avg/target-1)<3.e-5L)) throw std::runtime_error("Collinear limit failed");
    }
    for (unsigned seed:{432842u,871399u}) {
        const auto r=g.remainder(32,seed,hc_gluon_value);
        std::cout<<"Seed "<<seed<<" rem "<<r<<" total "<<v.born+g.sum.finite+v.qcd_finite+r<<std::endl;
        if (!std::isfinite(r)) throw std::runtime_error("Invalid hard remainder");
    }
} catch (const std::exception& e) {
    std::cerr<<e.what()<<std::endl;
    return 1;
}
