#pragma once
#include "massive_subtraction.hpp"
#if defined(HC_BOSON_PAIR) || defined(HC_CHARGED_BOSON)
#include "boson_virtual.hpp"
#elif defined(HC_GLUON_QUARK)
#include "gluon_beam.hpp"
#else
#include "fermion_virtual.hpp"
#endif
#include <cstring>
#include <sstream>

extern "C" long double hc_photon_value(const long double p[5][4]);
#ifdef HC_REAL_GLUON
extern "C" long double hc_gluon_value(const long double p[5][4]);
#endif
namespace hepcat::sm_loop::massive_ir {
inline channel inputs() {
    channel x{hc_energy,hc_parameters[5],hc_energy*hc_fraction/2,{}, {},
              hc_parameters[3],hc_parameters[4]};
    for (unsigned i=0;i<4;++i) {
        x.masses[i]=hc_m[i];
        x.charge[i]=hc_thirds[i]/3.L;
    }
    return x;
}
inline host_virtual evaluate_virtual(const model& sm,R z) {
#if defined(HC_BOSON_PAIR) || defined(HC_CHARGED_BOSON)
    return boson_virtual(sm,hc_energy,z);
#elif defined(HC_GLUON_QUARK)
    return gluon_virtual(sm,hc_energy,z);
#else
    return fermion_virtual(sm,hc_energy,z);
#endif
}

struct coefficients {
    R born,virt,pole,soft,real_pole,rem,total;
    R component(int part) const {
        if(!part) return total;
        if(part!=1 && part!=2) throw std::invalid_argument("Invalid signed component");
        // A smooth positive envelope avoids training an unsigned survey
        // on a sign-changing interference or a component with no support.
        const auto h=std::hypot(total,.125L*born);
        return (h+(part==1?total:-total))/2;
    }
};

inline coefficients evaluate(const model& sm,R z,int part=0) {
    const auto x=inputs();
    const born_point k(x,z);
    const auto v=evaluate_virtual(sm,z);
    const emission photon(k,v,false);
    auto soft=photon.sum;
#ifdef HC_REAL_GLUON
#ifdef HC_GLUON_QUARK
    const gluon_beam gluon(sm,k,v);
#else
    const emission gluon(k,v,true);
#endif
    soft.pole+=gluon.sum.pole;
    soft.finite+=gluon.sum.finite;
#endif
    const auto pole=v.ew_single+v.qcd_single;
    R second=v.qcd_double;
#ifdef HC_GLUON_QUARK
    second+=gluon.double_pole;
#endif
    if (!(v.born>0 && std::isfinite(v.born) &&
          std::abs(v.ew_double)+std::abs(second)+std::abs(pole+soft.pole)<1.e-7L*v.born)) {
        std::ostringstream s;
        s<<"Infrared pole check failed at z="<<z<<" Born="<<v.born
         <<" virtual="<<pole<<" radiation="<<soft.pole;
        throw std::runtime_error(s.str());
    }
    // Repeated calls at the same angle are reproducible. Independent
    // surveys and signs use separate random shifts for the real integral.
    const auto angle=double(z);
    std::uint64_t bits=0;
    std::memcpy(&bits,&angle,sizeof bits);
    const std::uint64_t seed=bits^(std::uint64_t(hc_seed+part*31207)*0x9e3779b97f4a7c15ULL);
    auto rem=photon.remainder(hc_samples,seed,hc_photon_value);
#ifdef HC_REAL_GLUON
    rem+=gluon.remainder(hc_samples,seed^0xbf58476d1ce4e5b9ULL,hc_gluon_value);
#endif
    const auto virt=v.ew_finite+v.qcd_finite;
    return {v.born,virt,pole,soft.finite,soft.pole,rem,v.born+virt+soft.finite+rem};
}
} // namespace hepcat::sm_loop::massive_ir
