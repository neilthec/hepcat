// One unpolarized SPINAS callback for the two integration engines.
#include "inputs.hpp"
#include "model.hpp"
#include "sm_ew.hpp"
#include HC_HEADER
#ifdef HC_NEUTRAL_PAIR
#include "sm_massive_photon.hpp"
#endif
#ifdef HC_CHARGED
#include "inclusive.hpp"
#endif
#ifdef HC_NEUTRINO_BOSON
#include "selection.hpp"
#endif
#include <cmath>
#include <iostream>
#include <cstdlib>

namespace {
const hepcat::model& model_point() {
    static const hepcat::model sm(hc_models,1,"SM",4);
    static const bool checked=[] {
        using namespace hepcat::sm_loop;
        const auto x=model_ew_inputs(sm);
        const long double actual[]={x.mz,x.mw,x.mh,x.alpha,model_alpha_s(sm),x.scale};
        const auto close=[](long double x,long double y) {
            return std::abs(x-y)<=1e-13L*std::abs(y);
        };
        for (unsigned i=0;i<6;++i) if (!close(actual[i],hc_parameters[i])) return false;
        for (unsigned i=0;i<x.masses.size();++i)
            if (!close(x.masses[i],hc_fermions[i])) return false;
        return true;
    }();
    if (!checked) throw std::invalid_argument("Model inputs have changed since export. Re-export the project.");
    return sm;
}

#ifdef HC_CHARGED
long double squared() {
    using namespace hepcat::sm_loop;
    const auto& sm=model_point();
    const charged_project::decay d(sm,hc_key,hc_field,hc_last);
    const auto& v=d.reduced();
    const auto f=sew_decay_current(sm,hc_key,hc_field,hc_last);
    return inclusive_decay_weight(sm,f,v,hc_energy,hc_m[1],hc_m[2]);
}
#elif defined(HC_NEUTRAL)
long double squared() {
    const neutral_project::decay x(model_point(),hc_key);
    long double value=0;
    for (int h:{-2,0,2}) {
        const auto a=x.amp(h,-1,1,.4L);
        value+=(std::norm(a.tree)+2*std::real(std::conj(a.tree)*a.finite))/3;
    }
    const auto expected=16*std::acos(-1.L)*hc_energy*x.reduced().inclusive_width;
    if (std::abs(value-expected)>1e-11L*value)
        throw std::runtime_error("Neutral helicity sum failed");
    return value;
}
#elif defined(HC_RADIATIVE)
long double squared() {
    const radiative_project::decay x(model_point(),hc_key);
    const auto value=x.squared(2,2,0)+x.squared(-2,-2,0);
    if (std::abs(value-x.reduced().squared)>1e-11L*value)
        throw std::runtime_error("Higgs helicity sum failed");
    return value;
}
#else
long double averaged(long double z, int part) {
    const auto& sm=model_point();
    constexpr long double e=hc_energy;
#if defined(HC_PAIR_CLOSED)
    // The observable integrates over the entire production angle. Fold
    // the already subtracted, integrated real correction onto the Born
    // distribution, which integrates to the same total with these cuts.
    using namespace hepcat::sm_loop;
    static pair_project::photonic_and_closed p(sm);
    static const auto k=make_two_mass_photon(sm,pair_project::beam,pair_project::field,e*e,
                                              pair_project::inputs());
    static const auto r=integrate_pair_radiation(k,pair_project::inputs().scale,48,hc_min_pair);
    p.set_kinematics(e*e,z);
    const auto v=p.ew_result();
    const auto pole=pair_soft_pole(k,z).total;
    if (!(std::abs(v.virt.single_pole+pole)+std::abs(v.virt.double_pole)<1.e-8L*v.born))
        throw std::runtime_error("Uncancelled soft pole in charged pair");
    return v.born*(1+r.real.finite/r.born)+v.virt.finite;
#elif defined(HC_NEUTRAL_PAIR) || defined(HC_EXCHANGE_PAIR)
#ifdef HC_NEUTRAL_PAIR
    static neutral_pair_project::process p(sm,hc_key,hc_field);
#else
    static exchange_pair_project::process p(sm,hc_key,hc_field);
#endif
    p.set_kinematics(e*e,z);
    const auto& v=p.result().virt;
#ifdef HC_NEUTRAL_PAIR
    if constexpr (hc_m[2]>0) {
        // One neutral s-channel at Born level. With both the photon
        // and all orientations integrated, rotational invariance makes
        // the final-state density proportional to the spin identity.
        // Only its ratio to Born is needed, at the actual invariant s.
        using namespace hepcat::sm_loop;
        static const auto rad=evaluate_massive_photon_at(
            sew_massive_photon(sm,hc_field,"Z"),sm,e*e,model_ew_inputs(sm));
        const auto born=p.amp2();
        if (!(rad.born>0 && std::abs(v.ir.real()+born*rad.real.single_pole/rad.born)
              <1.e-8L*born && std::abs(rad.double_pole)<1.e-10L*rad.born))
            throw std::runtime_error("Uncancelled final-pair photon pole");
        return born*(1+rad.real.finite/rad.born)+v.finite.real();
    }
#endif
    return p.amp2()+v.finite.real();
#elif defined(HC_GLUON_FUSION)
    return gluon_fusion_project::process(sm,hc_key,e,z).amp2();
#elif defined(HC_GLUON_CURRENT)
    return gluon_current_project::evaluate(sm,hc_key,{{e,z}}).at(0).averaged();
#elif defined(HC_GLUON_LEPTON)
    // This spin sum depends only on the fixed incident invariant.
    static const hepcat::sm_loop::gluon_leptons p(sm,hc_key);
    static const gluon_lepton_project::point x{p.evaluate(e)};
    return x.amp2();
#elif defined(HC_NEUTRAL_BOSON)
    return neutral_boson_project::process(sm,hc_key,e,z).amp2();
#elif defined(HC_NEUTRAL_ELASTIC)
    const auto x=neutral_elastic_project::process(sm,hc_key,e,z).average();
    return x.born+x.interference.real();
#elif defined(HC_NEUTRINO_BOSON)
    using namespace neutrino_boson_project;
    static process p(sm,incident,field);
    p.set_kinematics(e*e,z);
    return p.amp2()+(hc_born?p.interference().finite.real():0);
#elif defined(HC_FOUR_HIGGS)
    static hepcat::sm_loop::higgs_spinas p(sm);
    const auto m=hepcat::sm_loop::model_ew_inputs(sm).mh;
    const auto k=std::sqrt(e*e/4-m*m),x=k*std::sqrt((1-z)*(1+z));
    const long double a[]={e/2,0,0,k},b[]={e/2,0,0,-k},c[]={e/2,x,0,k*z},d[]={e/2,-x,0,-k*z};
    p.set_momenta(a,b,c,d);
    // Positive sampling pieces only. The loop square is exactly
    // subtracted from the first integral, including the final-state 1/2.
    if (part == 1) return std::norm(p.amp()+p.loop());
    if (part == 2) return std::norm(p.loop());
    return p.born_squared()+p.interference();
#else
#error "Missing SM loop integration kernel"
#endif
}
long double event(const double* p, int part) {
    // Both workers use future-directed four-momenta, beams first. The
    // invariants also work in a frame boosted along the incident axis.
    auto dot=[](const double* p,const double* q){
        return p[0]*q[0]-p[1]*q[1]-p[2]*q[2]-p[3]*q[3];
    };
    constexpr auto s=hc_energy*hc_energy;
    for (unsigned i=0;i<4;++i) {
        const auto* v=p+4*i;
        if (!(v[0]>0 && std::abs(dot(v,v)-hc_m[i]*hc_m[i])<1e-7*s))
            throw std::invalid_argument("Host four-momenta do not match the exported masses");
    }
    if (std::abs(2*dot(p,p+4)+hc_m[0]*hc_m[0]+hc_m[1]*hc_m[1]-s)>1e-7*s)
        throw std::invalid_argument("Host energy and HEPCAT energy disagree");
    auto energy=[](unsigned i) {
        return (s+(hc_m[i]-hc_m[i+1])*(hc_m[i]+hc_m[i+1]))/(2*hc_energy);
    };
    const auto ea=energy(0),eb=energy(2);
    const auto z=(ea*eb-dot(p,p+8))/std::sqrt((ea*ea-hc_m[0]*hc_m[0])*(eb*eb-hc_m[2]*hc_m[2]));
    if (!(std::abs(z)<=1+1e-7)) throw std::invalid_argument("Invalid CM angle in host");
    if (std::abs(z)>=hc_cut) return 0;
    return averaged(z,part)/hc_symmetry;
}
#endif
} // namespace

extern "C" double hc_event_part(const double* momenta, int part) try {
#ifdef HC_FOUR_HIGGS
    if (part < 0 || part > 2) throw std::invalid_argument("Invalid integration component");
#else
    if (part != 0) throw std::invalid_argument("No split required for this observable");
#endif
#if defined(HC_RADIATIVE) || defined(HC_NEUTRAL) || defined(HC_CHARGED)
    const double weight=squared();
#else
    const double weight=event(momenta,part);
#endif
#ifdef HC_FOUR_HIGGS
    if (!std::isfinite(weight) || (part != 0 && weight < 0))
        throw std::runtime_error("Invalid signed scattering component");
#elif defined(HC_CHARGED)
    // A fixed-order inclusive correction can overwhelm the Born term.
    // Only this constant signed contribution is integrated by magnitude.
    if (!std::isfinite(weight))
        throw std::runtime_error("Nonfinite signed decay correction");
#else
    if (!(weight>=0 && std::isfinite(weight)))
        throw std::runtime_error("Nonfinite or negative integrand in an unsigned survey");
#endif
    return weight;
} catch (const std::exception& x) {
    std::cerr<<"SM one-loop integration stopped. "<<x.what()<<std::endl;
    std::exit(EXIT_FAILURE);
}

extern "C" double hc_event(const double* momenta) {
    return hc_event_part(momenta, 0);
}
