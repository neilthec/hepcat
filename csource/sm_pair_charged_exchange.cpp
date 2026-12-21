#include "sm_pair_charged_bridge.hpp"
#include "sm_pair_ordered.hpp"
#include "sm_pair_weak_inputs.hpp"
#include "sm_pair_weak_kernel.hpp"
#include "sm_fermion_symbolic.hpp"

namespace hepcat::sm_loop {
namespace {
using S=photon_detail::scalar;
using spin=pair_detail::virtual_spin<S>;
using line=pair_detail::external_line<S>;
using mat=pair_detail::dyad<S>;
using end=pair_detail::chiral_end<S>;
using link=pair_detail::weak_link<S>;
using cycle=pair_detail::weak_cycle<S>;
const mat identity{1,0,0,1};

// Insert the spacelike transfer *after* projecting each current. The
// internal W mass, the external masses and the on-shell shifts stay fixed.
struct binder {
    Algebra& a;
    std::map<Id,Id> memo;
    binder(Algebra& a,S t):a(a),memo{{a.atom("LoopS"),t.get(a)}} {}
    Id apply(Id id) {
        if (auto it=memo.find(id);it!=memo.end()) return it->second;
        auto n=a.node(id);
        if (n.args.empty() || n.head=="ModelParameter") return id;
        for (auto& x:n.args) x=apply(x);
        if (n.head=="LoopC0") {
            n.head="LoopPairC";
            n.args.insert(n.args.begin(),2,a.integer(0));
        }
        return memo[id]=a.call(n.head,n.args);
    }
    S read(const amp_expression& x) {return S(a,apply(validation_detail::import_expression(a,x)));}
};

// Use external spinors ordered along each fermion current. The momentum
// p-q points out of the first current and into the second one.
struct transfer {
    const model& sm;
    Algebra& a;
    symbolic::inputs d;
    const model_particle& beam;
    const model_particle& field;
    S s,t,u,m,m2,w,g;
    spin crossed;
    S U,V,transverse,parallel;

    transfer(const model& sm,Algebra& a,const model_particle& f,const model_particle& h,
             const spin& state)
        :sm(sm),a(a),d(sm,a),beam(f),field(h),s(state.k.s),m(state.k.m),
         m2(m*m),crossed(state) {
        // Rationalize the small term in both spacelike transfers.
        const S B=2*state.ki*state.kf,small=-m2*m2/(s/2-m2+B);
        t=small-B*(1-state.z);
        u=small-B*(1+state.z);
        const S mw(a,d.mass("W+"));
        w=mw*mw;
        const auto first=d.coupling(f,h,"W-"),second=d.coupling(h,f,"W+");
        if (first.first!=second.first || first.second!=a.integer(0) || second.second!=a.integer(0))
            throw std::invalid_argument("Expected conjugate chiral charged interactions");
        g=S(a,first.first);
        auto& upper=crossed.initial;
        auto& lower=crossed.final;
        // The exchanged upper row is the outgoing charged fermion.
        // The lower row is the incident antineutrino. The column
        // spinors retain their positions. Apply the exchange sign once.
        std::swap(upper.left,lower.left);
        std::swap(upper.row,lower.row);
        crossed.L=state.p-state.Q;
        crossed.Q=state.p-state.L;
        const auto& K=crossed.L;
        const auto C=pair_detail::trace<S>([&](mat x,mat y) {
            return upper.sandwich(0,0,x)*lower.sandwich(0,0,y);
        });
        U=upper.sandwich(0,0,K);
        V=lower.sandwich(0,0,K);
        transverse=-g*g*(C-U*V/t)/(t-w);
        parallel=g*g*U*V/(t*w);
    }

    S tree() const {return transverse+parallel;}

    // Internal field shifts cancel against their two end variations.
    // Neither a relative mass change on the external spinors nor a
    // change of the external kinematics is part of this variation.
    S shifted() const {
        const auto b=pair_detail::boson_transfer(a,sm,t);
        const auto f=pair_detail::matter_transfer(a,sm,t);
        auto shift=[&](const std::string& name){
            const auto x=sew_fermion(sm,name,fermion_sector::full);
            return S(a,validation_detail::import_expression(a,x.left_ct));
        };
        return transverse*(b.transverse+f.transverse)+parallel*(b.parallel+f.parallel)+
               tree()*(shift(beam.name)+shift(field.name));
    }

    S vertex(bool upper) const {
        auto get=[&](bool along){
            return pair_detail::transfer_vertex(sm,upper?field.name:beam.name,
                           upper?beam.name:field.name,upper?"W+":"W-",along);
        };
        const auto proper=get(false),longitudinal=get(true);
        const auto& current=upper?crossed.initial:crossed.final;
        const auto& other=upper?crossed.final:crossed.initial;
        const auto& K=crossed.L;
        const auto& p=upper?crossed.p:crossed.P;
        const auto v=upper?V:U;
        const S displacement=other.sandwich(0,0,p)-spin::dot(p,K)*v/t;
        binder read(a,t);
        S result{};
        for (int i:{0,1}) {
            const auto& vector=i?proper.right:proper.left;
            const auto& div=i?longitudinal.right:longitudinal.left;
            const auto C=pair_detail::trace<S>([&](mat x,mat y) {
                return current.sandwich(i,i,x.at(i))*other.sandwich(0,0,y);
            });
            const S T=C-current.sandwich(i,i,K.at(i))*v/t;
            const S scalar=current.sandwich(1-i,i,identity);
            result=result-g*(T*read.read(vector.vertex)+scalar*displacement*read.read(vector.momentum))/(t-w)
                         +(upper?g:-g)*scalar*v*read.read(div.vertex)/(t*w);
        }
        return result;
    }

    // Chords (0,-p,-K,-Q) or (0,-p,-K,P) in the ordered exchange.
    // A removed denominator deletes its chord. The four exterior
    // squared masses are now unequal even though they came from pairs.
    S integral(const cycle& c,unsigned mask) const {
        const S A=c.links[0].mass2,B=c.links[1].mass2,x=c.upper_mass*c.upper_mass,y=c.lower_mass*c.lower_mass;
        const S a0=0,b0=m2,a1=c.crossed?m2:S(0),b1=c.crossed?S(0):m2;
        std::vector<S> entries;
        switch(mask) {
        case 0: entries={a0,b0,a1,b1,t,c.crossed?s:u,A,x,B,y}; break;
        case 1: entries={t,a1,b1,A,B,y}; break;
        case 2: entries={a0,b0,t,A,x,B}; break;
        case 3: entries={t,A,B}; break;
        }
        std::vector<Id> args(2);
        for (auto r:entries) args.push_back(r.get(a));
        const auto head=!mask?"LoopPairD":mask==3?"LoopPairB":"LoopPairC";
        S result{};
        auto add=[&](int i,int j,S weight){
            if (weight==0) return;
            args[0]=a.integer(i);
            args[1]=a.integer(j);
            result=result+weight*S(a,a.call(head,args));
        };
        if (mask) c.restore(crossed,mask,add);
        else c.sew(crossed,add);
        return result;
    }

    S boxes() const {
        S result{};
        pair_detail::pair_cycles(sm,beam,field,[&](const auto& x,const auto& y,
                const auto& A,const auto& B,const auto& lowerA,const auto& lowerB,bool cross) {
            const S mx(a,d.mass(x.name)),my(a,d.mass(y.name));
            auto coupling=[&](const auto& from,const auto& to,const auto& name){
                const auto v=d.coupling(from,to,name);
                return end{S(a,v.first),S(a,v.second)};
            };
            auto join=[&](bool second){
                const auto& hi=second?B:A;
                const auto& lo=second?lowerB:lowerA;
                const auto& b=sm.particle(hi);
                const auto up=coupling(second?field:beam,x,hi);
                const bool left=cross!=second;
                const auto down=coupling(left?beam:field,y,lo);
                const S M(a,d.mass(hi));
                return link{b.spin2==0,M*M,up,down,
                    second?up.divergence(m,mx):up.divergence(mx,0),
                    left?down.divergence(0,my):down.divergence(my,m)};
            };
            const cycle c{cross,true,mx,my,{join(false),join(true)}};
            for (unsigned mask=0;mask<4;++mask) result=result-integral(c,mask);
        },pair_detail::pair_order::exchanged);
        const S pi(a,a.atom("Pi"));
        return result/(16*pi*pi);
    }
};
} // namespace

exchange_pair_expression pair_detail::charged_exchange(const model& sm,const std::string& b,
                                                        const std::string& f,std::array<int,4> h) {
    const auto& beam=sm.particle(b);
    const auto& field=sm.particle(f);
    if (beam.name!=b || field.name!=f || beam.spin2!=1 || field.spin2!=1 ||
        beam.color!=1 || field.color!=1 || beam.mass!="0" || field.mass=="0" ||
        !has_exchange_pairing(sm,beam,field))
        throw std::invalid_argument("Expected a neutral lepton and its charged partner");
    Algebra a(&sm.algebra());
    const S s(a,a.atom("LoopS")),z(a,a.atom("LoopCosTheta"));
    const auto k=weak_inputs(sm,b,f,a,s,[&](Id i){return S(a,i);},true);
    auto expr=[&](S v){return amp_expression(a,v.get(a),{"0","0",field.mass,field.mass});};
    if (h[0]!=-1 || h[1]!=1) {
        const auto zero=expr(S{});
        return {zero,zero,zero,zero,zero,zero};
    }
    const virtual_spin<S> state(k,z,h);
    const transfer p(sm,a,beam,field,state);
    auto direct=pairing{sm,b,f,h,true}.neutral();
    auto read=[&](const amp_expression& x){return S(a,validation_detail::import_expression(a,x));};
    const auto born=p.tree(),loop=p.shifted()+p.vertex(true)+p.vertex(false)+p.boxes();
    auto total_born=expr(read(direct.born)+born),total_loop=expr(read(direct.loop)+loop);
    return {std::move(direct.born),expr(born),std::move(total_born),
            std::move(direct.loop),expr(loop),std::move(total_loop)};
}
} // namespace hepcat::sm_loop
