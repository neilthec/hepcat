#pragma once

#include "sm_counterterms.hpp"
#include "sm_fermion_symbolic.hpp"
#include "sm_pair_photon_algebra.hpp"
#include "sm_weak_sewing.hpp"

#include <map>
#include <utility>

namespace hepcat::sm_loop::ww_detail {

// Follow the charged end in the elementary table. A single Weyl kinetic
// factor suffices only for a diagonal, massless, left-handed partner.
inline std::string weak_partner(const model& sm,const std::string& beam) {
    Algebra a(&sm.algebra());
    symbolic::inputs ends(sm,a);
    const auto& f=sm.particle(beam);
    std::string name;
    for (const auto& row:sm.vertices()) {
        const auto& legs=row.legs;
        if (legs.size()!=3 || legs[0]!=beam || legs[2]!="W+") continue;
        const auto& n=sm.particle(legs[1]);
        if (!name.empty() || n.antiname!=legs[1] || n.mass!="0" || n.color!=f.color)
            throw std::invalid_argument("Expected one massless charged-current partner");
        const auto g=ends.coupling(f,n,"W+"),h=ends.coupling(n,f,"W-");
        if (g.second!=a.integer(0) || h.second!=a.integer(0))
            throw std::invalid_argument("Expected left-handed charged ends");
        name=n.name;
    }
    if (name.empty()) throw std::invalid_argument("Missing charged-current partner");
    return name;
}

// The sewn inverse momentum coefficient is 1 - Sigma_L. Between two
// unlike spin sums, adj(P) P adj(P) = t adj(P). The insertion is thus
// +Sigma_L times the tree exchange, with no extra power of 1/t. The two
// half field shifts at the vertices cancel the internal field subtraction.
inline ct_value partner_factor(const fermion_loop& f,const std::string& name,long double t) {
    return ct_value::variation(f.self_energy(name,t,fermion_sector::weak).left.value);
}

inline photon_detail::scalar partner_factor(Algebra& a,const model& sm,const std::string& name,
                                            photon_detail::scalar t) {
    const auto pencil=sew_fermion(sm,name,fermion_sector::weak);
    // LoopS in the two-point expression is the momentum squared of
    // this link. Bind once, without revisiting LoopS inside t itself.
    std::map<Id,Id> memo{{a.atom("LoopS"),t.get(a)}};
    auto bind=[&](auto& self,Id id)->Id {
        const auto hit=memo.find(id);
        if (hit!=memo.end()) return hit->second;
        const auto& node=a.node(id);
        if (node.args.empty() || node.head=="ModelParameter") return id;
        auto args=node.args;
        for (auto& x:args) x=self(self,x);
        const Id result=args==node.args ? id : a.call(node.head,std::move(args));
        memo.emplace(id,result);
        return result;
    };
    return {a,bind(bind,validation_detail::import_expression(a,pencil.left))};
}

// The four-dimensional dual projection of the same internal insertion
// retains only -2 B1. Keep it separate from the continued massive sum.
// Each allowed incoming vector end fixes its conjugate and the two masses.
template<class Visit>
void partner_dual_terms(Algebra& a,const model& sm,const std::string& name,Visit visit) {
    symbolic::inputs ends(sm,a);
    const auto& n=sm.particle(name);
    if (n.name!=name || n.spin2!=1 || n.mass!="0" || n.color!=1)
        throw std::invalid_argument("Expected a massless neutral partner");
    const Id unit=a.mul({a.exact(mpq_class(-1,8)),a.pow(a.atom("Pi"),-2)});
    for (const auto& row:sm.vertices()) {
        const auto& legs=row.legs;
        if (legs.size()!=3 || legs[0]!=name) continue;
        const auto& f=sm.particle(legs[1]);
        const auto& v=sm.particle(legs[2]);
        if (v.mass=="0") continue;
        if (v.spin2!=2 || f.antiname!=legs[1])
            throw std::invalid_argument("Expected a vector on the massless partner");
        const auto g=ends.coupling(n,f,legs[2]);
        const auto h=ends.coupling(f,n,sm.antiparticle(legs[2]));
        visit(a.mul({unit,g.first,h.first}),a.pow(ends.mass(f.name),2),a.pow(ends.mass(v.name),2));
    }
}

inline photon_detail::scalar projected_partner_factor(Algebra& a,const model& sm,
        const std::string& name,photon_detail::scalar t) {
    std::vector<Id> terms;
    partner_dual_terms(a,sm,name,[&](Id weight,Id m,Id b) {
        terms.push_back(a.mul({weight,a.call("LoopB1",{t.get(a),m,b})}));
    });
    return {a,a.add(terms)};
}

inline ct_value projected_partner_factor(const model& sm,const ew_inputs& in,const std::string& name,
                                         long double t) {
    Algebra a(&sm.algebra());
    validation::parameters pars;
    for (const auto& [k,v]:symbolic::bindings(sm,in)) pars[k]=v;
    pars["Pi"]=std::acos(-1.L);
    auto read=[&](Id id){return validation::evaluate_scalar(a,id,pars).real();};
    ct_value result{};
    partner_dual_terms(a,sm,name,[&](Id weight,Id m,Id b) {
        const auto moments=sewing_detail::bubble_moments(read(m),read(b),t,in.scale*in.scale);
        result=result+read(weight)*ct_value::variation(moments[1].value);
    });
    return result;
}

// Variation of a product of two charged ends. Contains the bosonic
// parameters, both W residues and both incident lepton residues.
photon_detail::scalar current_shift(Algebra&,const model&,const std::string& beam);

} // namespace hepcat::sm_loop::ww_detail
