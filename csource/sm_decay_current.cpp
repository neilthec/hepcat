#include "sm_decay_current.hpp"
#include "sm_yukawa.hpp"
#include "sm_gluon_cut.hpp"
#include "model.hpp"
#include "validation_numeric.hpp"
#include <algorithm>
#include <cmath>
#include <map>
#include <set>
#include <stdexcept>

namespace hepcat::sm_loop {
namespace {
using R=long double;
using std::string;
using namespace decay_current_detail;

void require(bool ok,const char* message) {
    if (!ok) throw std::invalid_argument(message);
}

// Algebraic scalar with exact integer literals. No masses or scales are
// substituted during a symbolic projection.
struct exact {
    Algebra* arena=nullptr;
    Id node{};
    int value=0;
    exact(int n=0) : value(n) {}
    exact(Algebra& a,Id n) : arena(&a),node(n) {}
    Id get(Algebra& a) const { return arena ? node : a.integer(value); }
    friend exact operator+(exact x,exact y) {
        auto* a=x.arena ? x.arena : y.arena;
        if (!a) return x.value+y.value;
        return {*a,a->add({x.get(*a),y.get(*a)})};
    }
    friend exact operator*(exact x,exact y) {
        auto* a=x.arena ? x.arena : y.arena;
        if (!a) return x.value*y.value;
        return {*a,a->mul({x.get(*a),y.get(*a)})};
    }
    friend exact operator-(exact x) { return -1*x; }
    friend exact operator-(exact x,exact y) { return x+(-y); }
    friend exact operator/(exact x,exact y) {
        auto* a=x.arena ? x.arena : y.arena;
        if (!a) throw std::logic_error("Missing symbolic denominator");
        return x*exact(*a,a->pow(y.get(*a),-1));
    }
};

struct labels {
    int h,j;
    labels(const decay_current_formula& f,int a,int b) {
        const int sign=f.conjugated ? -1 : 1;
        h=sign*a;
        j=f.crossed ? sign*b/2 : sign*b;
    }
};

// Color and spin sums are applied after the two independent coupling
// orders have been interfered with the same tree amplitude.
R interference(ct_value::number tree,ct_value::number loop) {
    return 2*std::real(std::conj(tree)*loop);
}
} // namespace

std::vector<std::array<string,3>> decay_current_channels(const model& sm) {
    require(!sm.is_feynman(),"Use a constructive SM model");
    const auto inputs=validation::model_parameters(sm);
    auto mass=[&](const model_particle& p) {
        if (p.mass=="0") return 0.L;
        const auto z=inputs.at(p.mass);
        require(z.imag()==0 && std::isfinite(z.real()) && z.real()>0,"Invalid pole mass");
        return z.real();
    };
    std::set<std::array<string,3>> result;
    for (const auto& row:sm.vertices()) {
        if (row.legs.size()!=3) continue;
        string a,b,v;
        for (const auto& name:row.legs) {
            const auto& p=sm.particle(name);
            if (p.spin2==1) (name==p.name ? a : b)=name;
            else v=name;
        }
        if (a.empty() || b.empty() || v.empty()) continue;
        const auto& V=sm.particle(v);
        if (V.mass=="0" || V.color!=1 || (V.spin2!=0 && V.spin2!=2)) continue;
        const R m=mass(sm.particle(a)), M=mass(sm.particle(b)), B=mass(V);
        if (m==0 && M==0) continue;
        if (B>m+M) result.insert({sm.antiparticle(v),a,b});
        if (M>m+B) {
            result.insert({sm.antiparticle(b),a,v});
            result.insert({b,sm.antiparticle(a),sm.antiparticle(v)});
        }
    }
    return {result.begin(),result.end()};
}

decay_current_formula sew_decay_current(const model& sm,const string& parent,
                                       const string& first,const string& second) {
    const auto sel=select_decay(sm,parent,first,second);
    const auto& p=sm.particle(parent);
    const auto& a=sm.particle(first);
    const auto& b=sm.particle(second);
    const bool crossed=p.spin2==1, conjugated=crossed && parent!=p.name;
    require(!sel.zero && a.spin2==1,"Expected an outgoing fermion current");
    if (crossed)
        require(first==(conjugated?a.antiname:a.name) && b.spin2==2 && b.mass!="0",
                "Expected fermion or antifermion followed by a massive vector");
    else
        require(first==a.name && second==b.antiname && b.spin2==1 &&
                (a.mass!="0" || b.mass!="0"),"Expected fermion then antifermion with a massive end");
    const string g=crossed ? p.name : b.name;
    const string v=crossed ? (conjugated ? sm.antiparticle(second) : second) : sm.antiparticle(parent);
    auto ew=sew_massive_current(sm,a.name,g,v);
    std::optional<open_line> qcd;
    if (a.color==3) qcd=sew_open_line(sm,a.name,g,v);
    return {parent,first,second,std::move(ew),std::move(qcd),crossed,conjugated,sel.states};
}

decay_current_expression decay_current_helicity(const decay_current_formula& f,const model& sm,
                                                int first,int second) {
    const auto state=std::find_if(f.states.begin(),f.states.end(),[&](const auto& x){
        return x.first==first && x.second==second;
    });
    require(state!=f.states.end(),"Unsupported outgoing helicity pair");
    const labels spin(f,first,second);
    Algebra a(&sm.algebra());
    const std::vector<string> masses{sm.particle(f.parent).mass,sm.particle(f.first).mass,
                                     sm.particle(f.second).mass};
    auto expr=[&](exact x){ return amp_expression(a,x.get(a),masses); };
    if (state->rule!=decay_rule::allowed) return {expr(0),expr(0),expr(0)};
    auto mass=[&](const string& key){ return exact(a,a.parse(sm.particle(key).mass)); };
    auto root=[&](exact x){ return exact(a,a.call("Power",{x.get(a),a.exact(mpq_class(1,2))})); };
    const auto m=mass(f.first), M=mass(f.ew.partner), V=mass(f.ew.boson);
    const auto P=f.crossed ? M : V, t=f.crossed ? V : M;
    auto sq=[](exact x){ return x*x; };
    const auto k=root((sq(P)-sq(m+t))*(sq(P)-sq(m-t)))/(2*P);
    auto large=[&](exact x){ return root(root(sq(x)+sq(k))+k); };
    const rest_frame<exact> axis{sm.particle(f.ew.boson).spin2==0,f.crossed,m,M,V,k,
                                 large(m),f.crossed?root(M):large(M),root(sq(V)+sq(k)),root(2)};
    auto project=[&](exact l,exact r,exact lp,exact rp) {
        return axis.project(spin.h,spin.j,l,r,lp,rp);
    };
    // The invariant is the on-shell boson mass squared, even when a
    // fermion is the parent. The diagonal photon and QCD moments use
    // this same invariant and the same ordered fermion masses.
    std::map<Id,Id> memo;
    auto bind=[&](auto& self,Id key)->Id {
        const auto node=a.node(key);
        if (node.head=="LoopS") return sq(V).get(a);
        if (node.args.empty() || node.head=="ModelParameter") return key;
        const auto old=memo.find(key);
        if (old!=memo.end()) return old->second;
        auto args=node.args;
        for (auto& i:args) i=self(self,i);
        return memo[key]=args==node.args ? key : a.call(node.head,std::move(args));
    };
    auto get=[&](const amp_expression& e) {
        return exact(a,bind(bind,validation_detail::import_expression(a,e)));
    };
    const auto& L=f.ew.left;
    const auto& Rr=f.ew.right;
    const auto born=project(get(L.tree),get(Rr.tree),0,0);
    auto ew=project(get(L.vertex)+get(L.counterterm),get(Rr.vertex)+get(Rr.counterterm),
                    get(L.momentum),get(Rr.momentum));
    auto exchange=[&](const open_line& line) {
        const auto pole=exact(a,a.pow(a.atom("LoopEpsilon"),-1));
        auto series=[&](const open_series& x) {
            return get(x.finite)+pole*(get(x.uv)+get(x.single_pole))+pole*pole*get(x.double_pole);
        };
        const auto left=attach(line,false,get,series), right=attach(line,true,get,series);
        return project(left.first,right.first,left.second,right.second);
    };
    if (f.ew.photon) ew=ew+exchange(f.ew.photon->vertex);
    return {expr(born),expr(ew),expr(f.qcd ? exchange(*f.qcd) : exact{})};
}

yukawa_qcd_expression sew_scalar_decay_qcd(const model& sm,const std::string& field,
        int first,int second,const running_yukawas& y) {
    const auto& q=y.quarks.at(field);
    const auto f=sew_decay_current(sm,"h",field,sm.antiparticle(field));
    const auto original=decay_current_helicity(f,sm,first,second);
    Algebra a(&sm.algebra());
    const auto b=validation_detail::import_expression(a,original.born);
    const auto v=validation_detail::import_expression(a,original.qcd);
    const auto r=a.exact(mpq_class(double(q.ratio))),d=a.exact(mpq_class(double(q.delta)));
    const auto m=sm.particle(field).mass;
    const std::vector<string> masses{sm.particle("h").mass,m,m};
    return {amp_expression(a,a.mul({r,b}),masses),
            amp_expression(a,a.mul({r,a.add({v,a.mul({d,b})})}),masses)};
}

decay_current_result evaluate_decay_current(const decay_current_formula& f,const model& sm,
                                            ew_inputs in,R alpha_s,massive_current_options options) {
    options.virtual_only=true;
    const auto ew=evaluate_massive_current(f.ew,sm,in,options);
    require(ew.crossed==f.crossed,"Input masses changed the selected decay crossing");
    const bool scalar=sm.particle(f.ew.boson).spin2==0;
    const R V=scalar?in.mh:f.ew.field==f.ew.partner?in.mz:in.mw;
    std::optional<rest_frame<R>> axis;
    std::pair<ct_value,ct_value> left,right;
    if (f.qcd) {
        require(alpha_s>0 && std::isfinite(alpha_s),"Expected positive strong coupling");
        const auto line=evaluate_open_line(*f.qcd,sm,V*V,in,alpha_s);
        const R m=line.mass, M=line.other_mass;
        const R P=f.crossed?M:V, t=f.crossed?V:M;
        const R k=std::sqrt((P-m-t)*(P+m+t)*(P-m+t)*(P+m-t))/(2*P);
        auto large=[&](R x){ return std::sqrt(std::hypot(x,k)+k); };
        axis=rest_frame<R>{scalar,f.crossed,m,M,V,k,large(m),f.crossed?std::sqrt(M):large(M),
                           std::hypot(V,k),std::sqrt(2.L)};
        left=attach(line,false);
        right=attach(line,true);
    }
    decay_current_result out;
    for (const auto& state:f.states) {
        const labels spin(f,state.first,state.second);
        const auto found=std::find_if(ew.helicities.begin(),ew.helicities.end(),[&](const auto& row){
            return row.first==spin.h && row.second==spin.j;
        });
        require(found!=ew.helicities.end(),"Missing rest-frame spin coefficient");
        const auto& x=found->amplitude;
        const auto w=found->weight;
        const ct_value y=axis ? axis->project(spin.h,spin.j,left.first,right.first,
                                              left.second,right.second) : ct_value{};
        out.helicities.push_back({state.first,state.second,x,y,w});
        out.born+=w*std::norm(x.tree);
        out.ew_pole+=w*interference(x.tree,x.ir);
        out.ew_finite+=w*interference(x.tree,x.finite);
        out.qcd_pole+=w*interference(x.tree,y.ir);
        out.qcd_finite+=w*interference(x.tree,y.finite);
    }
    return out;
}

decay_current_result evaluate_decay_current(const decay_current_formula& f,const model& sm) {
    return evaluate_decay_current(f,sm,model_ew_inputs(sm),f.qcd?model_alpha_s(sm):0);
}

} // namespace hepcat::sm_loop
