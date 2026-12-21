#include "sm_closed_pair.hpp"
#include "sm_gluon_cut.hpp"
#include "model.hpp"
#include "validation_numeric.hpp"

#include <cmath>
#include <map>
#include <stdexcept>

namespace hepcat::sm_loop {
namespace {
using std::string;
using R=long double;

// Keep linear combinations in the same arena for the symbolic projection.
struct coefficient {
    Algebra* a=nullptr;
    Id id{};
    Id get(Algebra& arena) const { return a?id:arena.integer(0); }
    friend coefficient operator+(coefficient x,coefficient y) {
        if (!x.a || !y.a) return x.a?x:y;
        return {x.a,x.a->add({x.id,y.id})};
    }
    friend coefficient operator*(coefficient x,coefficient y) {
        if (!x.a || !y.a) return {};
        return {x.a,x.a->mul({x.id,y.id})};
    }
    friend coefficient operator*(int n,coefficient x) {
        return x.a?coefficient{x.a,x.a->mul({x.a->integer(n),x.id})}:x;
    }
    friend coefficient operator-(coefficient x,coefficient y) {return x+(-1)*y;}
};
} // namespace

closed_pair_formula sew_closed_pair(const model& sm,const string& parent,const string& field) {
    const auto& f=sm.particle(field);
    if ((parent!="Z" && parent!="h") || f.spin2!=1 || f.name!=field || f.mass=="0")
        throw std::invalid_argument("Expected a massive charged fermion and an h or Z source");
    auto ew=sew_massive_current(sm,field,parent);
    std::optional<open_line> qcd;
    if (f.color==3) qcd=sew_open_line(sm,field,parent);
    return {parent,field,std::move(ew),std::move(qcd)};
}

decay_current_expression closed_pair_helicity(const closed_pair_formula& f,const model& sm,
                                               int h,int j) {
    if ((h!=-1 && h!=1) || (j!=-1 && j!=1)) throw std::invalid_argument("Expected spins +/-1");
    Algebra a(&sm.algebra());
    const auto& mass=sm.particle(f.field).mass;
    const auto& source=sm.particle(f.parent).mass;
    auto expr=[&](coefficient x){return amp_expression(a,x.get(a),{source,mass,mass});};
    const bool scalar=f.parent=="h";
    if (scalar && h!=j) return {expr({}),expr({}),expr({})};
    auto wrap=[&](Id i){return coefficient{&a,i};};
    auto root=[&](coefficient x){return wrap(a.call("Power",{x.id,a.exact(mpq_class(1,2))}));};
    const auto m=wrap(a.parse(mass)),M=wrap(a.parse(source));
    const auto E=wrap(a.exact(mpq_class(1,2)))*M;
    const auto k=wrap(a.atom("I"))*root(m*m-E*E);
    const auto two=root(wrap(a.integer(2)));
    auto project=[&](coefficient L,coefficient R,coefficient Lp,coefficient Rp) {
        return closed_pair_detail::project(scalar,h,j,m,E,k,two,L,R,Lp,Rp);
    };

    // The pole invariant stays real in the loop coefficients. Only the
    // external spinor products require complex continuation at this stage.
    std::map<Id,Id> bound{{a.atom("LoopS"),a.pow(M.id,2)}};
    auto bind=[&](auto& self,Id key)->Id {
        const auto known=bound.find(key);
        if (known!=bound.end()) return known->second;
        const auto n=a.node(key);
        if (n.args.empty() || n.head=="ModelParameter") return key;
        auto args=n.args;
        for (auto& child:args) child=self(self,child);
        return bound[key]=args==n.args?key:a.call(n.head,std::move(args));
    };
    auto get=[&](const amp_expression& x){
        return wrap(bind(bind,validation_detail::import_expression(a,x)));
    };
    auto exchange=[&](const open_line& line) {
        const auto pole=wrap(a.pow(a.atom("LoopEpsilon"),-1));
        auto series=[&](const open_series& x) {
            return get(x.finite)+pole*(get(x.uv)+get(x.single_pole))+pole*pole*get(x.double_pole);
        };
        const auto l=decay_current_detail::attach(line,false,get,series);
        const auto r=decay_current_detail::attach(line,true,get,series);
        return project(l.first,r.first,l.second,r.second);
    };
    const auto& L=f.ew.left;
    const auto& Rr=f.ew.right;
    const auto tree=project(get(L.tree),get(Rr.tree),{},{});
    auto ew=project(get(L.vertex)+get(L.counterterm),get(Rr.vertex)+get(Rr.counterterm),
                    get(L.momentum),get(Rr.momentum));
    if (f.ew.photon) ew=ew+exchange(f.ew.photon->vertex);
    return {expr(tree),expr(ew),expr(f.qcd?exchange(*f.qcd):coefficient{})};
}

continued_vertex_result evaluate_closed_pair(const closed_pair_formula& f,const model& sm,
                                        ew_inputs in,R alpha_s) {
    const bool scalar=f.parent=="h";
    const R M=scalar?in.mh:in.mz;
    const auto ew=massive_current_detail::evaluate_pair_ends(f.ew,sm,M*M,in,{},true);
    const R E=M/2,m=ew.m;
    const ct_value k(ct_value::number(0,std::sqrt((m-E)*(m+E))));
    std::pair<ct_value,ct_value> l,r;
    if (f.qcd) {
        if (!(alpha_s>0 && std::isfinite(alpha_s)))
            throw std::invalid_argument("Expected a positive strong coupling");
        const auto line=evaluate_open_line(*f.qcd,sm,M*M,in,alpha_s);
        l=decay_current_detail::attach(line,false);
        r=decay_current_detail::attach(line,true);
    }
    continued_vertex_result out;
    for (int h:{-1,1}) for (int j:{-1,1}) {
        auto project=[&](ct_value L,ct_value R,ct_value Lp,ct_value Rp) {
            return closed_pair_detail::project<ct_value>(scalar,h,j,m,E,k,std::sqrt(2.L),L,R,Lp,Rp);
        };
        out.helicities.push_back({h,j,project(ew.left.primary,ew.right.primary,
                                              ew.left.momentum,ew.right.momentum),
                                      project(l.first,r.first,l.second,r.second)});
    }
    return out;
}

continued_vertex_result evaluate_closed_pair(const closed_pair_formula& f,const model& sm) {
    return evaluate_closed_pair(f,sm,model_ew_inputs(sm),f.qcd?model_alpha_s(sm):0);
}
} // namespace hepcat::sm_loop
