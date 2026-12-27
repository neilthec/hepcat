// One unpolarized SPINAS callback for the two integration engines.
#include "inputs.hpp"
#ifdef HC_POLE_MAP
#include "angular_map.hpp"
#endif
#include "model.hpp"
#include "sm_ew.hpp"
#include HC_HEADER
#ifdef HC_GLUON_FUSION
#include <type_traits>
// Early SPINAS exports only have process(model, key, energy, cosine).
namespace gluon_fusion_project { struct channel; }
#endif
#ifdef HC_MASSIVE_IR
#include "radiative_event.hpp"
#elif defined(HC_FOUR_GLUON)
#include "gluon_virtual.hpp"
#include "gluon_jets.hpp"
namespace {
namespace jets=hepcat::sm_loop::gluon_jets;
constexpr jets::settings jet_inputs{hc_energy,hc_cut,hc_parameters[4],hc_parameters[5],
                                    hc_parameters[5],hc_soft,hc_collinear,hc_radius,
                                    hc_second_jet_fraction,hc_count_jets};
const jets::estimate& resolved_jets() {
    static const auto h=jets::hard(jet_inputs,hc_jet_draws,hc_jet_seed);
    return h;
}
}
extern "C" double hc_jet_error_pb() {
    return jets::error_pb(jet_inputs,resolved_jets());
}
#endif
#ifdef HC_NEUTRAL_PAIR
#include "sm_massive_photon.hpp"
#ifdef HC_INCLUSIVE_QCD
#include "qcd/pair_gluon.hpp"
#endif
#endif
#ifdef HC_INCLUSIVE_QCD
#include "sm_pair_gluon.hpp"
#include "sm_gluon_cut.hpp"
#endif
#ifdef HC_CHARGED
#include "inclusive.hpp"
#endif
#ifdef HC_NEUTRINO_BOSON
#include "selection.hpp"
#endif
#include <algorithm>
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
#ifdef HC_RUNNING_YUKAWA
        // Threshold inputs can change without changing kinematic masses.
        // Require agreement with the formulas and real emission at export.
        const auto y=running_yukawas::at(sm,hc_yukawa_scale);
        for (const auto& q:hc_yukawa_ratios)
            if (!close(y.quarks.at(q.field).ratio,q.ratio)) return false;
#endif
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
#ifdef HC_RUNNING_YUKAWA
    const auto y=running_yukawas::at(sm,hc_yukawa_scale);
    return inclusive_decay_weight(sm,f,v,hc_energy,hc_m[1],hc_m[2],&y);
#else
    return inclusive_decay_weight(sm,f,v,hc_energy,hc_m[1],hc_m[2]);
#endif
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
#ifdef HC_INCLUSIVE_QCD
// A finite NLO projection can be negative at some angles. The difference
// of the two positive components below is the original signed weight.
long double inclusive_component(long double value, long double born, int part) {
    if (!part) return value;
    return (std::hypot(value,.125L*born)+(part==1?value:-value))/2;
}

// A colorless beam leaves only the final singlet pair as gluon emitters.
// Its two ends are exactly the final-only photon square with the ratio
// of the strong and electromagnetic open-line factors. Do not rescale
// radiation from the beam or its interference with the final pair.
long double inclusive_strong(const hepcat::sm_loop::pair_gluon_result& g,
                             long double born, long double normalization,
                             const hepcat::sm_loop::integrated_photon& final) {
    using namespace hepcat::sm_loop;
    static const long double factor=[] {
        const auto& m=model_point();
        auto value=[&](fermion_sector sector) {
            const auto line=sew_open_line(m,hc_field,"Z",sector);
            return evaluate_open_line(line,m,hc_energy*hc_energy).loop_factor;
        };
        return value(fermion_sector::qcd)/value(fermion_sector::qed);
    }();
    if (!(normalization>0 && factor>0 && born>0 && std::abs(g.born-born)<1.e-8L*born))
        throw std::runtime_error("Inconsistent electroweak and strong Born weights");
    const auto norm=born*factor/normalization;
    if (!(std::abs(g.virt.double_pole+norm*final.double_pole)+
          std::abs(g.virt.single_pole+norm*final.single_pole)<1.e-8L*born))
        throw std::runtime_error("Uncancelled final-state gluon pole");
    return g.virt.finite+norm*final.finite;
}
#endif
#ifdef HC_GLUON_FUSION
template<class Channel>
long double fusion_weight(const hepcat::model& sm, long double e, long double z) {
    using gluon_fusion_project::process;
    constexpr bool prepared=std::is_constructible_v<process,const Channel&,long double,long double>;
#ifdef HC_FUSION_TRANSFER
    static_assert(prepared, "Re-export the gluon fusion project for spacelike transfer");
    z*=HC_FUSION_TRANSFER;
#endif
    if constexpr (prepared) {
        static const Channel channel(sm,hc_key);
        return process(channel,e,z).amp2();
    } else {
        return process(sm,hc_key,e,z).amp2();
    }
}
#endif

long double averaged(long double z, int part) {
    const auto& sm=model_point();
    constexpr long double e=hc_energy;
#if defined(HC_MASSIVE_IR)
    return hepcat::sm_loop::massive_ir::evaluate(sm,z,part).component(part);
#elif defined(HC_FOUR_GLUON)
    const auto v=hepcat::sm_loop::gluon_virtual(sm,e,z);
    const auto w=jets::inclusive(jet_inputs,z,v,resolved_jets().value);
    if (!part) return w;
    return (std::hypot(w,.125L*v.born)+(part==1?w:-w))/2;
#elif defined(HC_PAIR_CLOSED)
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
    auto result=v.born*(1+r.real.finite/r.born)+v.virt.finite;
#ifdef HC_INCLUSIVE_QCD
    return inclusive_component(result+inclusive_strong(p.gluon(),v.born,r.born,r.final),v.born,part);
#endif
    return result;
#elif defined(HC_NU_PAIR_TRANSFER)
#ifdef HC_NEUTRAL_PAIR
    using elastic=neutral_pair_project::elastic;
#else
    using elastic=exchange_pair_project::elastic;
#endif
    static const elastic p(sm,hc_key,hc_field,hc_like,hepcat::sm_loop::model_ew_inputs(sm));
    const auto v=p.evaluate(e*e,HC_NU_PAIR_TRANSFER*z);
    return v.born*(v.born+2*v.loop.finite.real());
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
        auto result=born*(1+rad.real.finite/rad.born)+v.finite.real();
#ifdef HC_INCLUSIVE_QCD
        static pair_gluon_project::process qcd(sm,hc_key,hc_field);
        qcd.set_kinematics(e*e,z);
        return inclusive_component(result+inclusive_strong(qcd.result(),born,rad.born,rad.real),born,part);
#endif
        return result;
    }
#endif
    return p.amp2()+v.finite.real();
#elif defined(HC_GLUON_FUSION)
    return fusion_weight<gluon_fusion_project::channel>(sm,e,z);
#elif defined(HC_GLUON_CURRENT)
    return gluon_current_project::evaluate(sm,hc_key,{{e,z}}).at(0).averaged();
#elif defined(HC_GLUON_LEPTON)
    static const hepcat::sm_loop::gluon_leptons p(sm,hc_key);
#ifdef HC_GLUON_TRANSFER
    // Both gluons have CM energy (s-m^2)/(2 sqrt(s)).
    constexpr long double m=hc_m[0]+hc_m[1];
    constexpr auto k=(e-m)*(e+m)/(2*e);
    const auto t=-2*k*k*(1-HC_GLUON_TRANSFER*z);
    return gluon_lepton_project::point::elastic_squared(p,t);
#else
    // Fusion and its CPT inverse depend only on the incident invariant.
    static const gluon_lepton_project::point x{p.evaluate(e)};
    return x.amp2();
#endif
#elif defined(HC_NEUTRAL_BOSON)
#ifdef HC_PREPARED_NEUTRAL_BOSON
    static const neutral_boson_project::channel prepared(sm,hc_key);
    return neutral_boson_project::process(prepared,e,z).amp2();
#else
    return neutral_boson_project::process(sm,hc_key,e,z).amp2();
#endif
#elif defined(HC_NEUTRAL_ELASTIC)
#ifdef HC_PREPARED_NEUTRAL_ELASTIC
    static const neutral_elastic_project::channel prepared(sm,hc_key);
    const auto x=neutral_elastic_project::process(prepared,e,z).average();
#else
    const auto x=neutral_elastic_project::process(sm,hc_key,e,z).average();
#endif
    return x.born+x.interference.real();
#elif defined(HC_NEUTRINO_BOSON)
    using namespace neutrino_boson_project;
#ifdef HC_NEUTRINO_TRANSFER
    static const transfer scattering(sm,hc_bosons,field,hc_anti);
    return scattering.weight(e*e,HC_NEUTRINO_TRANSFER*z);
#else
    static process p(sm,incident,field);
    p.set_kinematics(e*e,z);
    return p.amp2()+(hc_born?p.interference().finite.real():0);
#endif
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
long double event(const double* p, int part, bool map_cut) {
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
    // At fixed beam energy the two-body measure is flat in the
    // production cosine. Integrate directly over the accepted interval
    // to avoid a step at the boundary of a VEGAS cell. This is a change
    // of variable in the total integral only.
    if (!map_cut && std::abs(z)>=hc_cut) return 0;
#ifdef HC_POLE_MAP
    // A direct event or a point check always uses the supplied momenta.
    const auto sample = map_cut ? hepcat::sm_loop::pole_sample(z,hc_cut)
                                : hepcat::sm_loop::angular_sample{z,1.L};
    const auto cosine=sample.cosine, jacobian=sample.jacobian;
#else
    const auto cosine=map_cut ? hc_cut*std::clamp(z,-1.,1.) : z;
    const auto jacobian=map_cut ? hc_cut : 1.;
#endif
#ifdef HC_FINITE_ORDER
    // averaged() still uses the original incoming spin and color average.
    // The phase space and daughter divisor already refer to the new order.
    const auto square=hc_beam_ratio*averaged(hc_cosine_sign*cosine,part);
#else
    const auto square=averaged(cosine,part);
#endif
    return jacobian*square/hc_symmetry;
}
#endif
} // namespace

static double weight_at(const double* momenta, int part, bool map_cut) try {
#if defined(HC_FOUR_HIGGS) || defined(HC_MASSIVE_IR) || defined(HC_FOUR_GLUON) || defined(HC_INCLUSIVE_QCD)
    if (part < 0 || part > 2) throw std::invalid_argument("Invalid integration component");
#else
    if (part != 0) throw std::invalid_argument("No split required for this observable");
#endif
#if defined(HC_RADIATIVE) || defined(HC_NEUTRAL) || defined(HC_CHARGED)
    const double weight=squared();
#else
    const double weight=event(momenta,part,map_cut);
#endif
#if defined(HC_FOUR_HIGGS) || defined(HC_MASSIVE_IR) || defined(HC_FOUR_GLUON) || defined(HC_INCLUSIVE_QCD)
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

extern "C" double hc_event_part(const double* momenta, int part) {
    return weight_at(momenta,part,false);
}

#if defined(HC_MASSIVE_IR) || defined(HC_FOUR_GLUON)
extern "C" double hc_mapped_part(const double* momenta, int part) {
    return weight_at(momenta,part,true);
}
#endif

extern "C" double hc_event(const double* momenta) {
    return hc_event_part(momenta, 0);
}

#ifdef HC_FOUR_GLUON
extern "C" int hc_gluon_virtual(double cosine,double out[4]) try {
    const auto v=hepcat::sm_loop::gluon_virtual(model_point(),hc_energy,cosine);
    out[0]=v.born;
    out[1]=v.qcd_finite;
    out[2]=v.qcd_single;
    out[3]=v.qcd_double;
    return 0;
} catch (const std::exception& x) {
    std::cerr<<x.what()<<std::endl;
    return 1;
}
#endif

#ifdef HC_MASSIVE_IR
#ifdef HC_TAGGED
extern "C" int hc_jet_increment(unsigned draws,unsigned seed,double out[2]) try {
    (void)model_point();
    auto r=hepcat::sm_loop::massive_ir::increment(draws,seed);
    out[0]=r.pb;
    out[1]=r.error;
    return 0;
} catch (const std::exception& ex) {
    std::cerr<<ex.what()<<std::endl;
    return 1;
}
extern "C" double hc_jet_error_pb() try {
    return hepcat::sm_loop::massive_ir::resolved().error;
} catch (const std::exception& ex) {
    std::cerr<<ex.what()<<std::endl;
    return -1;
}
#endif
// Diagnostic API with the same generated matrix elements as the hosts.
extern "C" int hc_coefficients(double cosine,double out[7]) try {
    const auto v=hepcat::sm_loop::massive_ir::evaluate(model_point(),cosine);
    unsigned j=0;
    for(auto x:{v.born,v.virt,v.pole,v.soft,v.real_pole,v.rem,v.total}) out[j++]=x;
    return 0;
} catch(const std::exception& e) {
    std::cerr<<e.what()<<std::endl;
    return 1;
}
#endif

#ifdef HC_MASSIVE_IR
// Direct comparison of the emitted matrix element with the soft current.
// All entries are spin summed and averaged over the incident particles.
extern "C" int hc_radiation_check(double z,double w,double cos_theta,double phi,
                                   int strong,double out[3]) try {
    using namespace hepcat::sm_loop::massive_ir;
    auto real=hc_photon_value;
#ifdef HC_REAL_GLUON
    if (strong) real=hc_gluon_value;
#else
    if (strong) throw std::invalid_argument("No real gluon in this project");
#endif
    const born_point x(inputs(),z);
    const auto h=evaluate_virtual(model_point(),z);
    const R t=std::sqrt((1-cos_theta)*(1+cos_theta));
    const direction n{t*std::cos(phi),t*std::sin(phi),cos_theta};
    R p[5][4];
    const R energy=w*hc_energy/2;
    const R phase=x.recoil(energy,n,p);
    out[0]=real(p);
#ifdef HC_GLUON_QUARK
#ifdef HC_FINAL_GLUON
    const auto f=strong?gluon_final(model_point(),x,h).local(n):emission(x,h,false).local(n);
#else
    const auto f=strong?gluon_beam(model_point(),x,h).local(n):emission(x,h,false).local(n);
#endif
#else
    const auto f=emission(x,h,strong).local(n);
#endif
    out[1]=f/square(energy/(2*pi));
    out[2]=phase;
    return 0;
} catch(const std::exception& e) {
    std::cerr<<e.what()<<std::endl;
    return 1;
}
#endif
