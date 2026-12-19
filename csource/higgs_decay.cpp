#include "higgs_decay.hpp"
#include "higgs_top.hpp"
#include "higgs_vector.hpp"
#include "higgs_zgamma_fermion.hpp"
#include <cmath>
#include <stdexcept>

namespace hepcat::sm_loop {
decay_result higgs_decay(const model& sm, const higgs_inputs& p,
                         const std::string& channel) {
    using real = long double;
    const bool gg = channel=="gg";
    const bool za = channel=="za";
    if (!gg && !za && channel!="aa")
        throw std::invalid_argument("Expected aa, gg or za");
    const real alpha = gg ? p.alpha_s : p.alpha;
    for (real x : {p.mh,p.vev,alpha})
        if (!(x>0 && std::isfinite(x)))
            throw std::invalid_argument("Expected positive finite mass, vev and coupling");
    if (p.order<2 || p.order>1024 || sm.is_feynman() || sm.has_sewing_flags())
        throw std::invalid_argument("Use elementary SM and order 2 to 1024");
    decay_result out;
    const std::pair<const char*,real> flavors[] = {
        {"t",p.mt},{"b",p.mb},{"c",p.mc},{"s",p.ms},{"u",p.mu},{"d",p.md},
        {"e",p.me},{"m",p.mmu},{"l",p.mtau}
    };
    for (const auto& [f,m] : flavors) {
        if (!m || (gg && sm.particle(f).color==1)) continue;
        if (za) out.terms.emplace_back(f,higgs_zgamma_fermion(sm,f,p.mh,p.mz,p.mw,m,p.order).weighted);
        else out.terms.emplace_back(f,higgs_fermion(sm,f,p.mh,m,p.order,gg).weighted);
    }
    if (za) out.terms.emplace_back("W",higgs_zgamma_vector(sm,p.mh,p.mz,p.mw,p.order).weighted);
    else if (!gg) out.terms.emplace_back("W",higgs_vector(sm,p.mh,p.mw,p.order).weighted);
    // Coherent sum before taking the absolute square. The two equal
    // helicities are distinct states. There are eight diagonal colors.
    for (const auto& term:out.terms) out.form_factor += term.second;
    const real pi=std::acos(-1.L);
    const real phase=za ? (1-p.mz/p.mh)*(1+p.mz/p.mh) : 1;
    out.equal_helicity = out.form_factor*(alpha*p.mh*p.mh*phase/(4*pi*p.vev));
    out.squared = (gg ? 16 : 2)*std::norm(out.equal_helicity);
    out.width = phase*out.squared/((za ? 16 : 32)*pi*p.mh);
    if (!std::isfinite(out.width) || !std::isfinite(out.squared))
        throw std::overflow_error("Nonfinite Higgs decay rate");
    return out;
}
} // namespace hepcat::sm_loop
