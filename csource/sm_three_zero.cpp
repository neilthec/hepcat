#include "sm_three_zero.hpp"
#include "loop_sewing.hpp"
#include "sm_symbolic_inputs.hpp"
#include "sm_neutral_exchange.hpp"
#include "sm_spin_labels.hpp"
#include <algorithm>
#include <set>

namespace hepcat::sm_loop {
namespace {
using std::string;
using field=model_particle;
using loop_sewing::planner;
using loop_sewing::species;

bool null_vector(const field& f) {return f.spin2==2 && f.mass=="0";}

// Three vector insertions have odd reversal parity. Only the color
// singlet pair has the same trace in both orders. Check that every actual
// cycle has its conjugate and that the three vertices are vectorial.
bool reversed(const model& sm,const planner& plan,const species& legs) {
    Algebra a(&sm.algebra());
    symbolic::inputs d(sm,a);
    std::set<string> flows;
    loop_sewing::options opt;
    opt.proper_only=true;
    const bool complete=plan.for_each_cycle(legs,[&](const auto& c) {
        if (!c.closed_fermion || c.corners.size()!=3 || c.symmetry_divisor!=1) return false;
        const auto& flow=c.corners.front().next;
        const auto& f=sm.particle(flow);
        if (f.color!=3 || f.mass=="0") return false;
        for (const auto& k:c.corners) if (k.next!=flow) return false;
        for (const auto& l:legs) {
            const auto g=d.coupling(f,f,l);
            if (g.first!=g.second) return false;
        }
        return flows.insert(flow).second;
    },opt);
    if (!complete || flows.empty()) return false;
    for (const auto& flow:flows)
        if (!flows.count(plan.conjugate(flow)) || plan.conjugate(flow)==flow) return false;
    return true;
}

// At zero photon transfer the two insertions on the massive charged
// pair differentiate the two factors of the same self energy. The part
// multiplying its external derivative is proportional to the sum of
// the two charges. The loop derivative integrates to zero in D dimensions.
bool neutral_charge_zero(const model& sm,const planner& plan,const field& f,const string& photon) {
    if (f.mass!="0" || f.auxiliary!="L" || f.color!=1 || f.name==f.antiname) return false;
    if (photon!="A.+") return false; // pole subtraction implemented for the SM photon
    Algebra a(&sm.algebra());
    const symbolic::inputs d(sm,a);
    const auto zero=a.integer(0);
    const auto x=sew_neutral_exchange(sm,f.name,photon);
    if (validation_detail::import_expression(a,x.left.tree)!=zero ||
        validation_detail::import_expression(a,x.right.tree)!=zero) return false;
    std::multiset<std::pair<string,string>> fermion,vector;
    loop_sewing::options opt;
    opt.proper_only=true;
    const bool complete=plan.for_each_cycle({f.name,f.antiname,photon},[&](const auto& c) {
        if (c.corners.size()!=3 || c.corners[1].next!=c.corners[2].next) return false;
        const auto& first=c.corners[0].next;
        const auto& other=c.corners[1].next;
        const bool through=sm.particle(first).spin2==2;
        const auto v=through?first:plan.conjugate(other);
        const auto name=through?plan.conjugate(other):first;
        const auto& partner=sm.particle(name);
        const auto& w=sm.particle(v);
        if (partner.mass=="0" || partner.spin2!=1 || partner.name!=name ||
            w.spin2!=2 || w.mass=="0" || w.name!="W+") return false;
        const auto [l,r]=d.coupling(partner,partner,photon);
        const auto q=a.mul({a.integer(v==w.name?1:-1),d.vector_triplet(photon)});
        if (l!=r || a.add({l,q})!=zero) return false;
        (through?fermion:vector).emplace(name,v);
        return true;
    },opt);
    return complete && !fermion.empty() && fermion==vector;
}

exclusion select(const model& sm,const planner& plan,const species& names) {
    std::vector<string> singlet,adjoint;
    for (const auto& n:names) {
        const int color=sm.particle(n).color;
        if (color==1) singlet.push_back(n);
        else if (color==8) adjoint.push_back(n);
        else return exclusion::none;
    }
    if (adjoint.size()==1) return exclusion::single_adjoint;
    if (adjoint.size()==2 && adjoint[0]==adjoint[1] &&
        null_vector(sm.particle(adjoint[0])) && null_vector(sm.particle(singlet.front())) &&
        reversed(sm,plan,names)) return exclusion::reversed_trace;
    if (singlet.size()!=3) return exclusion::none;
    if (names[0]==names[1] && names[0]==names[2]) {
        const auto& f=sm.particle(names[0]);
        // For three identical massless vectors there is always an
        // equal-helicity pair. Its bracket has odd degree under exchange.
        if (null_vector(f)) return exclusion::massless_exchange;
        // Every transverse three-spin dyad product is odd under at
        // least one transposition, or linear in a fully alternating
        // combination of the three momenta. See the proof in the guide.
        if (f.spin2==2 && f.name==f.antiname) return exclusion::symmetric_vector_triple;
    }
    for (int i=0;i<3;++i) {
        const auto& v=sm.particle(names[i]);
        if (v.spin2!=2) continue;
        const auto& first=names[(i+1)%3];
        const auto& second=names[(i+2)%3];
        const auto& f=sm.particle(first);
        if (first==second && f.name==f.antiname) {
            if (f.spin2==0) return exclusion::scalar_exchange;
            if (f.spin2==2 && f.mass!="0" && null_vector(v)) return exclusion::equal_mass_exchange;
        }
        if (f.spin2==1 && plan.conjugate(first)==second && null_vector(v) &&
            neutral_charge_zero(sm,plan,f,names[i])) return exclusion::neutral_charge;
    }
    return exclusion::none;
}
} // namespace

cubic_projection project_cubic(const model& sm,const cubic_legs& legs) {
    const planner plan(sm);
    cubic_projection out;
    species names,masses;
    for (unsigned i=0;i<3;++i) {
        const auto n=spin_labels::resolve(sm,plan,legs[i]);
        const auto& f=sm.particle(n);
        names.push_back(n);
        masses.push_back(f.mass);
        out.spins[i]=spin_labels::spins(f,n);
    }
    loop_sewing::options opt;
    opt.proper_only=true;
    plan.for_each_configuration(names,[&](const auto&){++out.products;return true;},opt);
    out.rule=select(sm,plan,names);
    if (out.rule!=exclusion::none) {
        Algebra a(&sm.algebra());
        out.zero.emplace(a,a.integer(0),masses);
    }
    return out;
}
} // namespace hepcat::sm_loop
