#include "sm_scattering.hpp"
#include "sm_ew.hpp"
#include <optional>
#include "higgs_top.hpp"
#include "higgs_decay.hpp"
#include "validation_numeric.hpp"
#include "higgs_zgamma_fermion.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <memory>
#include <stdexcept>

namespace hepcat::sm_loop {
vector_scattering::vector_scattering(const model& sm)
    :vector_scattering(sm,model_ew_inputs(sm).mz) {}
vector_scattering::vector_scattering(const model& sm,double mz)
    :vector_scattering(sm,mz,model_ew_inputs(sm).mw) {}
vector_scattering::vector_scattering(const model& sm,double mz,double mw)
    :vector_scattering(sm,mz,mw,model_ew_inputs(sm).mh) {}
vector_scattering::vector_scattering(const model& sm,double mz,double mw,double mh)
  : mz_(mz),mw_(mw),mh_(mh),sm_(sm) {
    if (!(mh>0 && std::isfinite(mh)))
        throw std::invalid_argument("Expected a finite positive Higgs mass");
    unsigned i=0;
    for (const auto* name: {"t","b","c","s","u","d"}) {
        const auto neutral=neutral_current(sm,name,mz,mw);
        photon[i]=neutral.charge;
        vector_z[i]=neutral.vector_charge;
        axial_z[i]=neutral.axial_charge;
        gluon[i]=minimal_vector_charge(sm,name,true);
        ++i;
    }
}

vector_scattering::result vector_scattering::evaluate(
        const std::string& labels,const qed_nlo::event& momenta,
        double alpha,double alpha_s,const masses& m,bool alternate) const {
    const auto n=labels.size();
    const bool ww=labels=="ggww", hh=labels=="gghh";
    const int nz=(ww||hh) ? 2 : std::count(labels.begin(),labels.end(),'z');

    if (nz>2 || (nz && n!=4) || (n!=4 && n!=6) || std::count(labels.begin(),labels.end(),'g')!=2 ||
        (!ww && !hh && labels.find_first_not_of("agz")!=std::string::npos))
        throw std::invalid_argument("Expected two gluons with aa, za, zz, ww, hh or aaaa");
    if (!(alpha>0 && alpha_s>0 && std::isfinite(alpha) && std::isfinite(alpha_s)))
        throw std::invalid_argument("Invalid couplings");
    const double four_pi=4*std::acos(-1.);
    const double coupling=four_pi*alpha_s*std::pow(four_pi*alpha,int(n-2)/2);
    const double sw=std::sqrt((1-mw_/mz_)*(1+mw_/mz_));
    const double external_mass=ww?mw_:hh?mh_:mz_;
    const auto pars=validation::model_parameters(sm_,{{"MW",mw_},{"SW",sw},{"Mh",mh_},
                                                 {"EE",std::sqrt(four_pi*alpha)}});
    const auto vertex=[&](const std::vector<std::string>& legs) {
        for (const auto& row:sm_.vertices()) if (row.legs==legs) {
            const auto x=validation::evaluate_scalar(sm_.algebra(),row.factor,pars);
            if (x.imag()!=0 || !std::isfinite(x.real())) break;
            return double(x.real());
        }
        throw std::invalid_argument("Missing or unsupported SM three-point vertex");
    };
    unsigned iz=(ww||hh)?12:0;
    for (unsigned i=0;i<n;++i) if (labels[i]=='z') iz|=1u<<i;
    struct weights { double vector=0, axial=0; };
    std::map<std::pair<double,double>,weights> flavor;
    static const std::string quark[]={"t","b","c","s","u","d"};
    static const std::string anti[]={"T","B","C","S","U","D"};
    for (double mass:m)
        if (!std::isfinite(mass) || mass<0 || (n==6 && !mass))
            throw std::invalid_argument("Unsupported quark mass for this cycle");
    for (unsigned f=0;f<m.size();++f) {
        // The trace is delta^{ab}/2 in both orientations. A gluon
        // self-interaction feeding a single octet into the loop has
        // zero trace. Identical masses therefore share every spin sum.
        // A single axial insertion reverses the orientation sign
        // relative to the vector. The two-generator trace is symmetric,
        // so all axial terms cancel between reversed cycles.
        const double stripped=.5*gluon[f]*gluon[f]*std::pow(photon[f],int(n)-2-nz);
        if (ww) {
            if (f%2) continue;
            // Unit mixing matrix. For a given oriented cycle the sign
            // of the W fixes both flavors. Count each doublet only once.
            const auto plus=vertex({quark[f+1],anti[f],"W+"});
            const auto minus=vertex({quark[f],anti[f+1],"W-"});
            flavor[{m[f],m[f+1]}].vector+=stripped*plus*minus*mw_*mw_/(2*four_pi*alpha);
        } else if (hh) {
            if (!m[f]) continue;
            const double y=higgs_fermion_couplings(sm_,quark[f],mh_,m[f]).yukawa_over_sm;
            flavor[{m[f],0}].vector+=stripped*std::pow(y*m[f]/(2*mw_*sw),2);
        } else {
            auto& w=flavor[{m[f],0}];
            w.vector+=stripped*std::pow(vector_z[f],nz);
            if (nz==2) w.axial+=stripped*axial_z[f]*axial_z[f];
        }
    }
    result out;
    out.helicities.resize((1u<<(n-nz))*(hh ? 1 : nz==2 ? 9 : nz==1 ? 3 : 1));
    const double energy=momenta[0][0]+momenta[1][0];
    if (!(energy>0 && std::isfinite(energy))) throw std::invalid_argument("Bad energy");
    if (flavor.empty()) {
        // In the all-massless limit every quark Yukawa vanishes.
        // Both terms are zero, but still validate the physical event.
        qed_nlo::check_pair_event(momenta,iz,external_mass);
        out.scalar_exchange.resize(out.helicities.size());
        return out;
    }
    for (const auto& [pair,weight]:flavor) {
        const auto [mass,partner]=pair;
        // Suppress large tensor components. Restore the overall dimension
        // of the n-point amplitude after the dimensionless contraction.
        const double scale=std::max({mass,partner,energy});
        auto p=momenta;
        for (unsigned i=0;i<n;++i) for (auto& c:p[i]) c/=scale;
        const bool need_scalar=nz==2 && out.scalar_exchange.empty();
        qed_nlo::cycle_ports ports;
        ports.massive=iz;
        ports.external_mass=external_mass/scale;
        if (hh) ports.scalar=iz;
        if (ww) {
            ports.left=iz;
            ports.change=4;
            ports.partner_mass=partner/scale;
        }
        const auto a=qed_nlo::vector_cycle(p,n,mass/scale,alternate,ports,
                                           need_scalar ? &out.scalar_exchange : nullptr);
        if (need_scalar) for (auto& x:out.scalar_exchange) x*=scale*scale;
        const double normalization=coupling*std::pow(scale,4-int(n));
        for (unsigned i=0;i<a.size();++i) out.helicities[i]+=normalization*weight.vector*a[i];
        if (weight.axial!=0) {
            // Two chiral signs cancel on a massless line. For a massive
            // line the mass and momentum links must be kept distinct.
            ports.axial=iz;
            const auto odd=mass==0 ? a :
                qed_nlo::vector_cycle(p,n,mass/scale,alternate,ports);
            for (unsigned i=0;i<a.size();++i) out.helicities[i]+=normalization*weight.axial*odd[i];
        }
    }
    if (nz==2) {
        if (!ww && !hh && labels!="ggzz" && labels!="zzgg")
            throw std::invalid_argument("The scalar exchange currently requires a timelike gluon pair");
        double s=energy*energy;
        for (int j=1;j<=3;++j) s-=std::pow(momenta[0][j]+momenta[1][j],2);
        if (!(s>0 && mh_>0 && std::isfinite(mh_)) || s==mh_*mh_)
            throw std::invalid_argument("Invalid timelike invariant or zero-width Higgs pole");
        higgs_inputs input;
        input.mh=std::sqrt(s);
        input.vev=2*mw_*sw/std::sqrt(four_pi*alpha);
        input.alpha_s=alpha_s;
        input.mt=m[0]; input.mb=m[1]; input.mc=m[2];
        input.ms=m[3]; input.mu=m[4]; input.md=m[5];
        const auto triangle=higgs_decay(sm_,input,"gg").form_factor;
        const double decay=hh ? vertex({"h","h","h"}) :
                           ww ? -mw_*mw_*vertex({"W+","W-","h"}) :
                                -mz_*mz_*vertex({"Z","Z","h"});
        const auto factor=-std::complex<double>(triangle)*alpha_s*decay/
                          (2*std::acos(-1.)*double(input.vev)*(s-mh_*mh_));
        for (unsigned i=0;i<out.helicities.size();++i) {
            out.scalar_exchange[i]*=factor;
            out.helicities[i]+=out.scalar_exchange[i];
        }
    }
    double colors=8;
    for (unsigned i=0;i<2;++i) {
        if (labels[i]=='g') colors/=8;
        if (labels[i]=='z') colors*=2./3;
    }
    for (const auto& x:out.helicities) out.averaged+=std::norm(x)*colors/4;
    if (!std::isfinite(out.averaged)) throw std::runtime_error("Nonfinite spin sum");
    return out;
}
} // namespace hepcat::sm_loop

namespace {
using engine=hepcat::sm_loop::vector_scattering;
engine::result evaluate_gg(const char* directory,const double* p,double alpha,
                           double alpha_s,const double* mass, const char* labels="ggaa",
                           std::optional<double> mz={},std::optional<double> mw={},std::optional<double> mh={}) {
    if (!directory || !p || !mass) throw std::invalid_argument("Missing gg input");
    // Keep only the validated couplings, never cache a phase-space point.
    thread_local std::string loaded;
    thread_local std::unique_ptr<engine> process;
    thread_local std::optional<double> old_z,old_w,old_h;
    if (!process || loaded!=directory || mz!=old_z || mw!=old_w || mh!=old_h) {
        const hepcat::model sm(directory,1,"SM");
        const auto in=hepcat::sm_loop::model_ew_inputs(sm);
        process=std::make_unique<engine>(sm,mz.value_or(in.mz),mw.value_or(in.mw),mh.value_or(in.mh));
        old_z=mz; old_w=mw; old_h=mh;
        loaded=directory;
    }
    hepcat::qed_nlo::event event{};
    for (int j=0;j<4;++j) std::copy_n(p+4*j,4,event[j].begin());
    engine::masses m;
    std::copy_n(mass,6,m.begin());
    return process->evaluate(labels,event,alpha,alpha_s,m);
}
}

extern "C" double hepcat_gg_aa(const char* dir,const double* p,double a,double s,const double* m) {
    try { return evaluate_gg(dir,p,a,s,m).averaged; }
    catch (...) { return std::numeric_limits<double>::quiet_NaN(); }
}
extern "C" int hepcat_gg_aa_helicities(const char* dir,const double* p,double a,
                                       double s,const double* m,double* output) {
    if (!output) return -1;
    try {
        const auto result=evaluate_gg(dir,p,a,s,m);
        for (int h=0;h<16;++h) output[h]=8*std::norm(result.helicities[h]);
        return 0;
    } catch (...) { return -1; }
}

extern "C" double hepcat_gg_za(const char* dir,const double* p,double a,double s,
                               const double* m,double mz,double mw) {
    try { return evaluate_gg(dir,p,a,s,m,"ggza",mz,mw).averaged; }
    catch (...) { return std::numeric_limits<double>::quiet_NaN(); }
}
extern "C" int hepcat_gg_za_helicities(const char* dir,const double* p,double a,
                                       double s,const double* m,double mz,double mw,
                                       double* output) {
    if (!output) return -1;
    try {
        const auto result=evaluate_gg(dir,p,a,s,m,"ggza",mz,mw);
        for (int h=0;h<24;++h) output[h]=8*std::norm(result.helicities[h]);
        return 0;
    } catch (...) { return -1; }
}

extern "C" double hepcat_gg_zz(const char* dir,const double* p,double a,double s,
                               const double* m,double mz,double mw,double mh) {
    try { return evaluate_gg(dir,p,a,s,m,"ggzz",mz,mw,mh).averaged; }
    catch (...) { return std::numeric_limits<double>::quiet_NaN(); }
}
extern "C" int hepcat_gg_zz_helicities(const char* dir,const double* p,double a,
                                       double s,const double* m,double mz,double mw,
                                       double mh,double* output) {
    if (!output) return -1;
    try {
        const auto result=evaluate_gg(dir,p,a,s,m,"ggzz",mz,mw,mh);
        for (int h=0;h<36;++h) output[h]=8*std::norm(result.helicities[h]);
        return 0;
    } catch (...) { return -1; }
}

extern "C" double hepcat_gg_ww(const char* dir,const double* p,double a,double s,
                               const double* m,double mz,double mw,double mh) {
    try { return evaluate_gg(dir,p,a,s,m,"ggww",mz,mw,mh).averaged; }
    catch (...) { return std::numeric_limits<double>::quiet_NaN(); }
}
extern "C" int hepcat_gg_ww_helicities(const char* dir,const double* p,double a,
                                       double s,const double* m,double mz,double mw,
                                       double mh,double* output) {
    if (!output) return -1;
    try {
        const auto result=evaluate_gg(dir,p,a,s,m,"ggww",mz,mw,mh);
        for (int h=0;h<36;++h) output[h]=8*std::norm(result.helicities[h]);
        return 0;
    } catch (...) { return -1; }
}

extern "C" double hepcat_gg_hh(const char* dir,const double* p,double a,double s,
                               const double* m,double mz,double mw,double mh) {
    try { return evaluate_gg(dir,p,a,s,m,"gghh",mz,mw,mh).averaged; }
    catch (...) { return std::numeric_limits<double>::quiet_NaN(); }
}
extern "C" int hepcat_gg_hh_helicities(const char* dir,const double* p,double a,
                                       double s,const double* m,double mz,double mw,
                                       double mh,double* output) {
    if (!output) return -1;
    try {
        const auto result=evaluate_gg(dir,p,a,s,m,"gghh",mz,mw,mh);
        for (int h=0;h<4;++h) output[h]=8*std::norm(result.helicities[h]);
        return 0;
    } catch (...) { return -1; }
}
