#pragma once
#include "sm_pair_charged_bridge.hpp"
#include "sm_massive_exchange.hpp"
#include "sm_pair_weak_inputs.hpp"
#include "sm_pair_weak_kernel.hpp"
#include "sm_fermion_symbolic.hpp"

namespace hepcat::sm_loop::pair_detail::charged {
using S=photon_detail::scalar;
using spin=pair_detail::virtual_spin<S>;
using mat=pair_detail::dyad<S>;
using end=pair_detail::chiral_end<S>;
using link=pair_detail::weak_link<S>;
using cycle=pair_detail::weak_cycle<S>;
const mat identity{1,0,0,1};

// Insert the squared transfer *after* projecting each current. The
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

    // Upper column/row are the members of a charged doublet. Lower
    // row/column are the two members of the outgoing doublet. The
    // two doublets may coincide if this is the exchanged pairing.
    const model_particle &n1,&f1,&n2,&f2;
    S t,ac,ad,m1,m2,n,w,g;
    const spin& crossed;
    int sign;
    S U,V;
    exchange_detail::massive_link<S> link_data;

    // Read the charge from the ordered incoming fermion line. Crossing
    // the two doublet members reverses the charge at both ends and also
    // reverses the charge used to project each proper vertex.
    std::string source_end() const {
        std::string found;
        for (const auto& v:sm.vertices()) {
            const auto& r=v.legs;
            if (r.size()!=3 || r[0]!=n1.name || (r[2]!="W+" && r[2]!="W-")) continue;
            if (!found.empty() || r[1]!=f1.antiname)
                throw std::invalid_argument("Expected a unique charged partner");
            found=r[2];
        }
        if (found.empty()) throw std::invalid_argument("Missing charged transition");
        return found;
    }

    transfer(const model& sm,Algebra& a,const model_particle& n1,const model_particle& f1,
             const model_particle& n2,const model_particle& f2,const spin& state,
             S invariant,S ac,S ad,bool exchange)
        :sm(sm),a(a),d(sm,a),n1(n1),f1(f1),n2(n2),f2(f2),t(invariant),ac(ac),ad(ad),
         m1(a,d.mass(f1.name)),m2(a,d.mass(f2.name)),n(a,d.mass(n2.name)),crossed(state),sign(exchange?-1:1) {
        const S mw(a,d.mass("W+"));
        w=mw*mw;
        const auto charge=source_end();
        const auto first=d.coupling(n1,f1,charge),second=d.coupling(f2,n2,sm.antiparticle(charge));
        if (first.first!=second.first || first.second!=a.integer(0) || second.second!=a.integer(0))
            throw std::invalid_argument("Expected conjugate chiral charged interactions");
        g=S(a,first.first);
        const auto& upper=crossed.initial;
        const auto& lower=crossed.final;
        const auto& K=crossed.L;
        const auto C=pair_detail::trace<S>([&](mat x,mat y) {
            return upper.sandwich(0,0,x)*lower.sandwich(0,0,y);
        });
        U=upper.sandwich(0,0,K);
        V=lower.sandwich(0,0,K);
        link_data={t,w,sign*g*g*C,sign*g*g*U*V};
    }

    S tree() const {return link_data.born();}

    // Internal field shifts cancel against their two end variations.
    // Neither a relative mass change on the external spinors nor a
    // change of the external kinematics is part of this variation.
    S field(const model_particle& state,fermion_sector sector) const {
        const auto x=sew_fermion(sm,state.name,sector);
        return S(a,validation_detail::import_expression(a,x.left_ct));
    }

    S shifted() const {
        const auto b=pair_detail::boson_transfer(a,sm,t);
        const auto f=pair_detail::matter_transfer(a,sm,t);
        constexpr auto ew=fermion_sector::electroweak;
        const auto first=field(n1,ew)+field(f1,ew);
        const auto wave=sign<0?first:(first+field(n2,ew)+field(f2,ew))/2;
        return tree()*(wave+b.coupling+f.coupling)
             + link_data.insertion(b.transverse+f.transverse,b.dyad+f.dyad);
    }

    S gluon(bool incoming=false) const {
        constexpr auto qcd=fermion_sector::qcd;
        const auto& n=incoming?n1:n2;
        const auto& f=incoming?f1:f2;
        if (n.color!=3 || f.color!=3) throw std::invalid_argument("Expected a colored current");
        return vertex(incoming,true)+tree()*(field(n,qcd)+field(f,qcd))/2;
    }

    S vertex(bool upper,bool gluon=false) const {
        const auto charge=source_end();
        const auto proper=pair_detail::transfer_vertex(sm,upper?f1.name:n2.name,
                           upper?n1.name:f2.name,upper?sm.antiparticle(charge):charge,false,gluon);
        const auto& current=upper?crossed.initial:crossed.final;
        const auto& other=upper?crossed.final:crossed.initial;
        const auto& K=crossed.L;
        const auto& p=upper?crossed.p:crossed.P;
        const auto v=upper?V:U;
        // Contract the p and (p-q) coefficients with the massive link.
        // For (p-q)=+K or -K the factor 1-t/w cancels the link exactly.
        const S displacement=other.sandwich(0,0,p)-spin::dot(p,K)*v/w;
        binder read(a,t);
        S result{};
        for (int i:{0,1}) {
            const auto& vector=i?proper.right:proper.left;
            const auto C=pair_detail::trace<S>([&](mat x,mat y) {
                return current.sandwich(i,i,x.at(i))*other.sandwich(0,0,y);
            });
            const S contraction=C-current.sandwich(i,i,K.at(i))*v/w;
            const S scalar=current.sandwich(1-i,i,identity);
            result=result+sign*g*(contraction*read.read(vector.vertex)
                                +scalar*displacement*read.read(vector.momentum))/(t-w)
                         -sign*(upper?g:-g)*scalar*v*read.read(vector.displacement.value())/w;
        }
        return result;
    }

    // Chords (0,-p,-K,-Q) or (0,-p,-K,P) in the ordered pairing.
    // A removed denominator deletes its chord. The four exterior
    // squared masses are independent of the crossing.
    S integral(const cycle& c,unsigned mask) const {
        const S A=c.links[0].mass2,B=c.links[1].mass2,x=c.upper_mass*c.upper_mass,y=c.lower_mass*c.lower_mass;
        const S first(a,d.mass(n1.name));
        const S a0=first*first,b0=m1*m1,a1=c.crossed?m2*m2:n*n,b1=c.crossed?n*n:m2*m2;
        std::vector<S> entries;
        switch(mask) {
        case 0: entries={a0,b0,a1,b1,t,c.crossed?ac:ad,A,x,B,y}; break;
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

    S boxes(bool adjoint=false) const {
        const S first(a,d.mass(n1.name));
        S result{};
        pair_detail::ordered_pair_cycles(sm,n1,f1,f2,n2,[&](const auto& x,const auto& y,
                const auto& A,const auto& B,const auto& lowerA,const auto& lowerB,bool cross) {
            // A single adjoint link projects onto the octet tensor.
            // Two adjoint links cannot mediate a charged transition.
            const bool g1=sm.particle(A).color==8,g2=sm.particle(B).color==8;
            if (g1 && g2) throw std::logic_error("Two adjoint links in a charged current");
            if ((g1 || g2)!=adjoint) return;
            const S mx(a,d.mass(x.name)),my(a,d.mass(y.name));
            auto coupling=[&](const auto& from,const auto& to,const auto& name){
                const auto v=d.coupling(from,to,name);
                return end{S(a,v.first),S(a,v.second)};
            };
            auto join=[&](bool second){
                const auto& hi=second?B:A;
                const auto& lo=second?lowerB:lowerA;
                const auto& b=sm.particle(hi);
                const auto up=coupling(second?f1:n1,x,hi);
                const bool left=cross!=second;
                const auto down=coupling(left?n2:f2,y,lo);
                const S M(a,d.mass(hi));
                return link{b.spin2==0,M*M,up,down,
                    second?up.divergence(m1,mx):up.divergence(mx,first),
                    left?down.divergence(n,my):down.divergence(my,m2)};
            };
            const cycle c{cross,true,mx,my,{join(false),join(true)}};
            for (unsigned mask=0;mask<4;++mask) result=result+sign*integral(c,mask);
        },sign<0);
        const S pi(a,a.atom("Pi"));
        return result/(16*pi*pi);
    }
};
} // namespace hepcat::sm_loop::pair_detail::charged
