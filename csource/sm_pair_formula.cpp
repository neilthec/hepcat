#include "sm_massive_pair.hpp"
#include "sm_neutral_exchange.hpp"
#include "sm_pair_spin.hpp"
#include "sm_symbolic_inputs.hpp"
#include "loop_sewing.hpp"

#include <cmath>
#include <stdexcept>

namespace hepcat::sm_loop {
namespace {
void require(bool ok,const char* reason) {
    if (!ok) throw std::invalid_argument(reason);
}
}

massive_pair_formula sew_massive_pair(const model& sm,const std::string& beam,
                                     const std::string& field) {
    const auto& f=sm.particle(beam);
    const auto& g=sm.particle(field);
    require(f.name==beam && f.spin2==1 && f.color==1 && g.name==field && g.spin2==1 &&
            g.mass!="0" && beam!=field,"Expected lepton beams and a distinct massive fermion pair");
    for (const auto& row:sm.vertices()) if (row.legs.size()==3 && row.legs[0]==beam &&
            row.legs[1]==g.antiname && (row.legs[2]=="W+" || row.legs[2]=="W-"))
        throw std::invalid_argument("Charged tree exchange needs a second pairing");
    massive_pair_formula out{beam,field,
        {sew_neutral_exchange(sm,beam,"A.+"),sew_neutral_exchange(sm,beam,"Z")},
        {sew_massive_exchange(sm,field,"A.+"),sew_massive_exchange(sm,field,"Z")},{},{beam}};
    Algebra ar(&sm.algebra());
    symbolic::inputs inputs(sm,ar);
    loop_sewing::planner plan(sm);
    loop_sewing::options opt;
    opt.proper_only=true;
    auto anti=[&](const std::string& n){return plan.conjugate(n);};
    plan.for_each_configuration({beam,f.antiname,field,g.antiname},[&](const auto& config) {
        const auto& c=config.loop.corners;
        require(c.size()==4 && !config.loop.closed_fermion,"Expected two open lines");
        const int step=sm.particle(c[0].next).spin2==1?1:3;
        auto link=[&](unsigned i){return step==1?c[i].next:anti(c[3-i].next);};
        require(c[step].leaves==2,"Unexpected second fermion pairing");
        const bool crossed=c[2].leaves==4;
        const auto& x=sm.particle(link(0));
        const auto& y=sm.particle(link(2));
        const auto A=link(3),B=link(1);
        const auto& u=sm.particle(A);
        const auto& v=sm.particle(B);
        if (!u.spin2 || !v.spin2) return true; // vanishing beam Yukawa
        require(u.spin2==2 && v.spin2==2 && u.color==1 && v.color==1,
                "Two electroweak vector links required");
        auto weights=[&](const auto& a,const auto& b,const auto& boson) {
            auto g=inputs.coupling(a,b,boson);
            return std::array<Id,2>{g.first,g.second};
        };
        const auto a=weights(f,x,A),b=weights(f,x,B);
        const auto d=weights(g,y,crossed?B:anti(A)),e=weights(g,y,crossed?A:anti(B));
        pair_cycle link_pair{A,B,y.name,crossed,{}};
        for (int h:{0,1}) for (int i:{0,1}) for (int j:{0,1}) {
            const auto w=ar.mul({a[h],b[h],d[i],e[j]});
            if (w!=ar.integer(0))
                link_pair.weights.push_back({h,i,j,amp_expression(ar,w,{"0","0",g.mass,g.mass})});
        }
        out.light.push_back(x.name);
        if (!link_pair.weights.empty()) out.cycles.push_back(std::move(link_pair));
        return true;
    },opt);
    require(!out.cycles.empty(),"No connecting cycles found");
    return out;
}

namespace {
// A small exact scalar type lets the same spin products act on numbers
// and on nodes in a caller-owned algebra. An unattached integer is a
// literal from the two-component basis, never a floating-point fit.
struct scalar {
    Algebra* arena=nullptr;
    Id node{};
    int literal=0;
    scalar(int n=0):literal(n) {}
    scalar(Algebra& a,Id n):arena(&a),node(n) {}
    Id get(Algebra& a) const {return arena?node:a.integer(literal);}
    friend scalar operator+(scalar x,scalar y) {
        auto* p=x.arena?x.arena:y.arena;
        if(!p) return x.literal+y.literal;
        return {*p,p->add({x.get(*p),y.get(*p)})};
    }
    friend scalar operator*(scalar x,scalar y) {
        auto* p=x.arena?x.arena:y.arena;
        if(!p) return x.literal*y.literal;
        return {*p,p->mul({x.get(*p),y.get(*p)})};
    }
    friend scalar operator-(scalar x){return (-1)*x;}
    friend scalar operator-(scalar x,scalar y){return x+(-y);}
    friend scalar operator/(scalar x,int n) {
        auto& a=*x.arena;
        return {a,a.mul({x.node,a.exact(mpq_class(1,n))})};
    }
};

} // namespace

massive_pair_expression massive_pair_helicity(const massive_pair_formula& f,const model& sm,
                                              std::array<int,4> h) {
    for(int i:h) require(i==1 || i==-1,"Fermion helicities must be +1 or -1");
    const auto& mass=sm.particle(f.field).mass;
    Algebra a(&sm.algebra());
    auto num=[&](Id x){return scalar(a,x);};
    auto expr=[&](scalar x){return amp_expression(a,x.get(a),{"0","0",mass,mass});};
    if(h[0]==h[1]) return {expr(0),expr(0),expr(0),expr(0),expr(0)};
    auto get=[&](const amp_expression& x){return num(validation_detail::import_expression(a,x));};
    auto atom=[&](const std::string& name){return num(a.atom(name));};
    auto inv=[&](scalar x){return num(a.pow(x.get(a),-1));};
    auto sq=[](scalar x){return x*x;};
    auto root=[&](scalar x){return num(a.call("Power",{x.get(a),a.exact(mpq_class(1,2))}));};
    auto m=[&](const std::string& name){return num(a.parse(sm.particle(name).mass));};
    const int beam=h[0]>0;
    const auto s=atom("LoopS"),E=root(s),M=m(f.field),z=atom("LoopCosTheta");
    const auto k=root(s/4-M*M),large=root(E/2+k);
    const pair_detail::spin<scalar> pol(E,M,k,root((1+z)/2),root((1-z)/2),large,
                                        M*inv(large),beam,h[2],h[3]);
    const scalar den[]={inv(s),inv(s-sq(m("Z")))};
    const auto pole=inv(atom("LoopEpsilon"));
    scalar tree,ends,middle,boxes;
    // The incoming and outgoing field variations are independent.
    std::map<Id,Id> memo;
    auto partner=[&](auto& self,Id id)->Id {
        if (memo.count(id)) return memo.at(id);
        auto n=a.node(id);
        if (n.head=="DeltaLeft" || n.head=="DeltaRight")
            return a.atom("DeltaPartner"+n.head.substr(5));
        if (n.args.empty() || n.head=="ModelParameter") return id;
        for(auto& j:n.args) j=self(self,j);
        return memo[id]=a.call(n.head,n.args);
    };
    scalar incoming[2],outgoing[2];
    for (int v:{0,1}) {
        const auto& initial=beam?f.incident[v].right:f.incident[v].left;
        incoming[v]=get(initial.tree);
        const auto upper=get(initial.vertex)+get(initial.counterterm)+get(initial.photon_finite)
                         +pole*get(initial.photon_single)+pole*pole*get(initial.photon_double);
        const auto& line=f.final[v].photon.value().vertex;
        auto series=[&](const open_series& w){
            return get(w.finite)+pole*(get(w.uv)+get(w.single_pole))+pole*pole*get(w.double_pole);
        };
        scalar lower;
        for(int i:{0,1}) {
            const auto& final=i?f.final[v].right:f.final[v].left;
            const auto factor=pol.current(i),momentum=pol.momentum(i);
            outgoing[v]=outgoing[v]+factor*get(final.tree);
            const auto ct=num(partner(partner,get(final.counterterm).node));
            auto qed=[&](const open_series& vector,const open_series& axial) {
                return get(line.loop_factor)*(get(line.primary_coupling)*series(vector)
                      +(i?-1:1)*get(line.axial_coupling)*series(axial));
            };
            lower=lower+factor*(get(final.vertex)+ct+qed(line.primary,line.axial))
                       +momentum*(get(final.momentum)+qed(line.momentum,line.axial_momentum));
        }
        tree=tree+den[v]*incoming[v]*outgoing[v];
        ends=ends+den[v]*(incoming[v]*lower+upper*outgoing[v]);
    }
    for(int i:{0,1}) for(int j:{0,1}) {
        const auto self=num(a.call(i!=j?"LoopRenAZ":i?"LoopRenZZ":"LoopRenAA",{s.node}));
        middle=middle-den[i]*den[j]*incoming[i]*outgoing[j]*self;
    }
    for(const auto& cycle:f.cycles) {
        const auto U=sq(m(cycle.first)),V=sq(m(cycle.second)),mu=m(cycle.partner);
        const bool hasU=sm.particle(cycle.first).mass!="0",hasV=sm.particle(cycle.second).mass!="0";
        const auto d=M*M-s/2+(cycle.crossed?1:-1)*E*k*z;
        for (const auto& w:cycle.weights) if(beam==w.beam) {
            std::map<std::array<int,3>,scalar> factors;
            auto add=[&](int n,int i,int j,scalar t) {
                if (j>i) std::swap(i,j);
                auto& coefficient=factors[{n,i,j}];
                coefficient=coefficient+t;
            };
            pol.sew(w.in,w.out,cycle.crossed,mu,hasU?inv(U):0,hasV?inv(V):0,hasU,hasV,add);
            scalar product;
            for(auto& [key,value]:factors) {
                const auto [n,i,j]=key;
                if(value.get(a)==a.integer(0)) continue;
                std::vector<Id> args{a.integer(i),a.integer(j)};
                auto append=[&](std::initializer_list<scalar> slots){
                    for(auto v:slots) args.push_back(v.get(a));
                };
                if(n==2) append({s,U,V});
                if(n==3) append({s,M*M,M*M,U,V,mu*mu});
                if(n==4) append({0,0,M*M,M*M,s,d,U,0,V,mu*mu});
                product=product+value*num(a.call(n==2?"LoopPairB":n==3?"LoopPairC":"LoopPairD",args));
            }
            boxes=boxes+get(w.factor)*product;
        }
    }
    const auto reduced=boxes*inv(sq(atom("Pi")))/16;
    return {expr(tree),expr(ends),expr(middle),expr(reduced),expr(ends+middle+reduced)};
}
} // namespace hepcat::sm_loop
