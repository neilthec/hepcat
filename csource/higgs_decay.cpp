#include "higgs_decay.hpp"
#include "higgs_top.hpp"
#include "higgs_vector.hpp"
#include "higgs_zgamma_fermion.hpp"
#include "loop_sewing.hpp"
#include <cmath>
#include <map>
#include <set>
#include <stdexcept>

namespace hepcat::sm_loop {
higgs_cycles sew_higgs_cycles(const model& sm,const std::string& channel) {
    const bool gg=channel=="gg",za=channel=="za";
    if ((!gg && !za && channel!="aa") || sm.is_feynman() || sm.has_sewing_flags())
        throw std::invalid_argument("Expected aa, gg or za with an elementary constructive model");
    // The integrated kernels already sum both charged orientations. The
    // spin-one kernel also includes the regular two-link product. Group the
    // generated cycles before calling either kernel, once per species.
    const loop_sewing::species legs={"h",za?"Z":gg?"G.+":"A.+",gg?"G.+":"A.+"};
    std::map<std::string,std::set<std::string>> triangles;
    bool contact=false;
    loop_sewing::options opt;
    opt.proper_only=true;
    loop_sewing::planner(sm).for_each_cycle(legs,[&](const loop_sewing::cycle& c) {
        const auto& links=c.corners;
        const auto& flow=links.front().next;
        const auto& f=sm.particle(flow);
        for (const auto& corner:links) if (corner.next!=flow)
            throw std::invalid_argument("Unsupported mixed Higgs loop");
        if (c.symmetry_divisor!=1 || (!c.closed_fermion && (gg || f.name!="W+")))
            throw std::invalid_argument("Unsupported Higgs loop");
        if (links.size()==3) {
            if (!triangles[f.name].insert(flow).second)
                throw std::logic_error("Duplicate Higgs triangle");
        } else if (links.size()==2 && links.front().leaves==1 && f.name=="W+" && !contact)
            contact=true;
        else throw std::invalid_argument("Unexpected Higgs contact product");
        return true;
    },opt);
    for (const auto& [name,flows]:triangles) if (flows.size()!=2)
        throw std::invalid_argument("Missing conjugate Higgs triangle for "+name);
    const bool vector=triangles.erase("W+")!=0;
    if (vector!=contact || vector==gg)
        throw std::invalid_argument("Incomplete charged-vector Higgs sewing");

    higgs_cycles out;
    out.vector=vector;
    for (const auto& item:triangles) out.fermions.insert(item.first);
    return out;
}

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
    auto [triangles,vector]=sew_higgs_cycles(sm,channel);
    decay_result out;
    const std::pair<const char*,real> flavors[] = {
        {"t",p.mt},{"b",p.mb},{"c",p.mc},{"s",p.ms},{"u",p.mu},{"d",p.md},
        {"e",p.me},{"m",p.mmu},{"l",p.mtau}
    };
    for (const auto& [f,m] : flavors) {
        if (!triangles.erase(f) || !m) continue;
        if (za) out.terms.emplace_back(f,higgs_zgamma_fermion(sm,f,p.mh,p.mz,p.mw,m,p.order).weighted);
        else out.terms.emplace_back(f,higgs_fermion(sm,f,p.mh,m,p.order,gg).weighted);
    }
    if (!triangles.empty())
        throw std::invalid_argument("Missing Higgs input mass for "+*triangles.begin());
    if (vector) {
        if (za) out.terms.emplace_back("W",higgs_zgamma_vector(sm,p.mh,p.mz,p.mw,p.order).weighted);
        else out.terms.emplace_back("W",higgs_vector(sm,p.mh,p.mw,p.order).weighted);
    }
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
