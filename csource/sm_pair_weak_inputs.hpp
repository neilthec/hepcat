#pragma once
#include "sm_pair_photon_algebra.hpp"
#include "sm_two_mass_photon.hpp"

namespace hepcat::sm_loop::pair_detail {

inline bool has_exchange_pairing(const model& sm,const model_particle& f,const model_particle& g) {
    for (const auto& v:sm.vertices()) if (v.legs.size()==3 &&
        ((v.legs[0]==f.name && v.legs[1]==g.antiname) ||
         (v.legs[0]==g.name && v.legs[1]==f.antiname))) return true;
    return false;
}

// The same two-component products work with a chiral incident pair.
// In particular an absent Born photon coupling does not suppress a
// photon coupled to a charged partner inside a weak three-end product.
template<class T,class Convert>
two_mass_parameters<T> weak_inputs(const model& sm,const std::string& beam,
                                   const std::string& field,Algebra& a,T s,Convert get,
                                   bool isolate=false) {
    const auto& f=sm.particle(beam);
    if (f.mass!="0") return photon_detail::inputs(sm,beam,field,a,s,get,isolate);
    const auto& g=sm.particle(field);
    if (beam!=f.name || f.color!=1 || f.spin2!=1 || field!=g.name || g.spin2!=1 ||
        (beam==field && !isolate) || (g.color!=1 && g.color!=3))
        throw std::invalid_argument("Expected a neutral lepton beam and a distinct fermion pair");
    if (!isolate && has_exchange_pairing(sm,f,g))
        throw std::invalid_argument("An exchange current requires a second fermion pairing");
    for (const auto& v:sm.vertices()) if (v.legs.size()==3) {
        if (v.legs[2]!="Z" && ((v.legs[0]==beam && v.legs[1]==f.antiname) ||
            (g.mass=="0" && v.legs[0]==field && v.legs[1]==g.antiname)))
            throw std::invalid_argument("Unexpected coupling on a massless neutral lepton");
    }
    symbolic::inputs d(sm,a);
    const auto u=d.coupling(f,f,"Z"),v=d.coupling(g,g,"Z");
    if (u.first==a.integer(0) || u.second!=a.integer(0) ||
        (g.mass=="0" && (v.first==a.integer(0) || v.second!=a.integer(0))))
        throw std::invalid_argument("Expected a left-handed neutral lepton current");
    T charge{},yukawa{};
    if (g.mass!="0") {
        const auto w=d.coupling(g,g,"A.+"),y=d.coupling(g,g,"h");
        if (w.first!=w.second || y.first!=y.second)
            throw std::invalid_argument("Expected a vector charge and scalar Higgs coupling");
        charge=get(w.first);
        yukawa=get(y.first);
    }
    const T z=get(d.mass("Z")),h=get(d.mass("h"));
    return {{s,get(d.mass(field)),z*z,T{},charge,get(u.first),T{},get(v.first),get(v.second),
             T(g.color)},T{},h*h,T{},yukawa};
}

// Bits 3,2 and 1,0 encode each pair in particle-antiparticle order,
// with the positive helicity stored as one. The chiral pair is (-,+).
inline bool active_weak_spin(const two_mass_parameters<long double>& k,unsigned slot) {
    return (k.beam_mass!=0 || slot/4==1) && (k.m!=0 || slot%4==1);
}

// Only the weak projections admit a neutral massless beam. Keep the
// two-mass photon evaluator and its inclusive cuts strictly massive.
inline void require_weak_region(const two_mass_parameters<long double>& k) {
    if (k.beam_mass!=0 || k.beam_charge!=0) return require_two_mass(k);
    if (!(k.m>=0 && (k.m>0 || k.final_charge==0) && std::isfinite(k.s) &&
          k.s>4*k.m*k.m && k.s!=k.mz2 && k.s!=k.mh2))
        throw std::invalid_argument("Require an open pair away from neutral poles");
}

inline two_mass_evaluator weak_base(const model& sm,const std::string& beam,
                                    const std::string& field,long double s,ew_inputs in) {
    if (sm.particle(beam).mass!="0") return make_two_mass_photon(sm,beam,field,s,in);
    Algebra a(&sm.algebra());
    validation::parameters values;
    for (const auto& [name,x]:symbolic::bindings(sm,in)) values[name]=x;
    auto get=[&](Id i) {
        const auto x=validation::evaluate_scalar(a,i,values);
        if (x.imag()!=0 || !std::isfinite(x.real()))
            throw std::invalid_argument("Expected finite real masses and couplings");
        return x.real();
    };
    two_mass_evaluator k{weak_inputs(sm,beam,field,a,s,get)};
    require_weak_region(k);
    return k;
}
} // namespace hepcat::sm_loop::pair_detail
