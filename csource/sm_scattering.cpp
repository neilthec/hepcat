#include "sm_scattering.hpp"
#include "higgs_top.hpp"
#include "higgs_zgamma_fermion.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <memory>
#include <stdexcept>

namespace hepcat::sm_loop {
vector_scattering::vector_scattering(const model& sm,double mz,double mw) : mz_(mz) {
    unsigned i=0;
    for (const auto* name: {"t","b","c","s","u","d"}) {
        const auto neutral=neutral_current(sm,name,mz,mw);
        photon[i]=neutral.charge;
        vector_z[i]=neutral.vector_charge;
        gluon[i]=minimal_vector_charge(sm,name,true);
        ++i;
    }
}

vector_scattering::result vector_scattering::evaluate(
        const std::string& labels,const qed_nlo::event& momenta,
        double alpha,double alpha_s,const masses& m,bool alternate) const {
    const auto n=labels.size();
    const int nz=std::count(labels.begin(),labels.end(),'z');
    const int iz=nz?int(labels.find('z')):-1;
    if (nz>1 || (nz && n!=4) || (n!=4 && n!=6) || std::count(labels.begin(),labels.end(),'g')!=2 ||
        labels.find_first_not_of("agz")!=std::string::npos)
        throw std::invalid_argument("Expected two gluons with aa, za or aaaa");
    if (!(alpha>0 && alpha_s>0 && std::isfinite(alpha) && std::isfinite(alpha_s)))
        throw std::invalid_argument("Invalid couplings");
    const double four_pi=4*std::acos(-1.);
    const double coupling=four_pi*alpha_s*std::pow(four_pi*alpha,int(n-2)/2);
    std::map<double,double> flavor;
    for (unsigned f=0;f<m.size();++f) {
        if (!std::isfinite(m[f]) || m[f]<0 || (n==6 && !m[f]))
            throw std::invalid_argument("Unsupported quark mass for this cycle");
        // The trace is delta^{ab}/2 in both orientations. A gluon
        // self-interaction feeding a single octet into the loop has
        // zero trace. Identical masses therefore share every spin sum.
        // A single axial insertion reverses the orientation sign
        // relative to the vector. The two-generator trace is symmetric,
        // so all axial terms cancel between reversed cycles.
        flavor[m[f]]+=.5*gluon[f]*gluon[f]*std::pow(photon[f],int(n)-2-nz)
                       *(nz ? vector_z[f] : 1.);
    }
    result out;
    out.helicities.resize(nz ? 3*(1u<<(n-1)) : (1u<<n));
    const double energy=momenta[0][0]+momenta[1][0];
    if (!(energy>0 && std::isfinite(energy))) throw std::invalid_argument("Bad energy");
    for (const auto& [mass,weight]:flavor) {
        // Suppress large tensor components. Restore the overall dimension
        // of the n-point amplitude after the dimensionless contraction.
        const double scale=std::max(mass,energy);
        auto p=momenta;
        for (unsigned i=0;i<n;++i) for (auto& c:p[i]) c/=scale;
        const auto a=qed_nlo::vector_cycle(p,n,mass/scale,alternate,iz,mz_/scale);
        const double normalization=weight*coupling*std::pow(scale,4-int(n));
        for (unsigned i=0;i<a.size();++i) out.helicities[i]+=normalization*a[i];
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
                           double alpha_s,const double* mass, bool za=false,
                           double mz=91.1876,double mw=80.4) {
    if (!directory || !p || !mass) throw std::invalid_argument("Missing gg input");
    // Keep only the validated couplings, never cache a phase-space point.
    thread_local std::string loaded;
    thread_local std::unique_ptr<engine> process;
    thread_local double old_z=0, old_w=0;
    if (!process || loaded!=directory || mz!=old_z || mw!=old_w) {
        process=std::make_unique<engine>(hepcat::model(directory,1,"SM"),mz,mw);
        old_z=mz; old_w=mw;
        loaded=directory;
    }
    hepcat::qed_nlo::event event{};
    for (int j=0;j<4;++j) std::copy_n(p+4*j,4,event[j].begin());
    engine::masses m;
    std::copy_n(mass,6,m.begin());
    return process->evaluate(za?"ggza":"ggaa",event,alpha,alpha_s,m);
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
    try { return evaluate_gg(dir,p,a,s,m,true,mz,mw).averaged; }
    catch (...) { return std::numeric_limits<double>::quiet_NaN(); }
}
extern "C" int hepcat_gg_za_helicities(const char* dir,const double* p,double a,
                                       double s,const double* m,double mz,double mw,
                                       double* output) {
    if (!output) return -1;
    try {
        const auto result=evaluate_gg(dir,p,a,s,m,true,mz,mw);
        for (int h=0;h<24;++h) output[h]=8*std::norm(result.helicities[h]);
        return 0;
    } catch (...) { return -1; }
}
