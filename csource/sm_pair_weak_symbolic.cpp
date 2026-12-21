#include "sm_pair_ordered_spin.hpp"
#include "sm_massive_exchange.hpp"
#include "sm_pair_charged_bridge.hpp"
#include "sm_pair_ordered.hpp"
#include "sm_pair_weak.hpp"
#include "sm_pair_weak_inputs.hpp"
#include "sm_pair_dressing.hpp"
#include "sm_pair_photon_algebra.hpp"
#include "sm_ew_radial.hpp"
#include "sm_ww_neutral_kernel.hpp"
#include "loop_sewing.hpp"
#include "sewing_model.hpp"
#include "validation_numeric.hpp"

namespace hepcat::sm_loop {
namespace {
using S=photon_detail::scalar;
using Ch=ew_channel;

// Differentiate before fixing the transfer at either the charge
// subtraction point or the pole of an external massive vector.
struct jet {
    S value,slope;
    friend jet operator+(jet x,jet y) {return {x.value+y.value,x.slope+y.slope};}
    friend jet operator-(jet x,jet y) {return {x.value-y.value,x.slope-y.slope};}
    friend jet operator*(S x,jet y) {return {x*y.value,x*y.slope};}
};
S tadpole(Algebra& a,S x) {
    return x==0 ? S(0) : S(a,a.call("LoopTadpole",{x.get(a)}));
}

struct exact_rules {
    using coefficient=S;
    using term=jet;
    S a,b,s,D,half;
    jet left,right;
    struct {jet B[3],A;} t;
    bool slope;
    exact_rules(Algebra& ar,S x,S y,S q,bool differentiate)
        :a(x),b(y),s(q),D(ar,ar.atom("D")),half(ar,ar.exact(mpq_class(1,2))),
         left{tadpole(ar,x),0},right{tadpole(ar,y),0},slope(differentiate) {
        const std::vector<Id> args{s.get(ar),a.get(ar),b.get(ar)};
        for (int n=0;n<3;++n) {
            const auto head="LoopB"+std::to_string(n);
            t.B[n].value=S(ar,ar.call(head,args));
            if (slope) {
                // Keep soft endpoints in the continued integral. Only
                // the equal, massive zero-transfer slope is elementary.
                t.B[n].slope=s==0 && !(a==0) && a.get(ar)==b.get(ar)
                    ? 1/((n+2)*(n+3)*a) : S(ar,ar.call(head+"Prime",args));
            }
        }
        // d A0(X)/ds = (x^2-x) B0(X) before the parameter integral.
        t.A={a*t.B[0].value+(b-a-s)*t.B[1].value+s*t.B[2].value+
             half*(a+b)-half*s/3,slope?t.B[2].value-t.B[1].value:S(0)};
    }
    jet times(jet f) const {return {s*f.value,slope?f.value+s*f.slope:S(0)};}
    jet dimension(jet f) const {return D*f;}
    jet average(jet f) const {return (1/D)*f;}
};

struct boson_ends {
    Algebra& a;
    const model& sm;
    symbolic::inputs ends;
    sewing_model prepared;
    loop_sewing::planner plan;
    S w,z,h,e,g,sw,cw,unit,c0,c1;
    S get(Id id) const {return {a,id};}
    S real(S x) const {return get(a.call("LoopRealPart",{x.get(a)}));}
    S sq(S x) const {return x*x;}

    boson_ends(Algebra& ar,const model& table)
        :a(ar),sm(table),ends(sm,a),prepared(make_sewing_model(sm)),plan(prepared) {
        const auto mw=get(ends.mass("W+")),mz=get(ends.mass("Z"));
        w=sq(mw); z=sq(mz); h=sq(get(ends.mass("h")));
        e=get(ends.vector_triplet("A.+")); g=get(ends.vector_triplet("Z"));
        sw=get(ends.v)*get(ends.e)/(2*mw);
        cw=mw/mz;
        unit=1/(16*sq(get(a.atom("Pi"))));
        const auto& open=prepared.blocks.open_contacts;
        const auto& aa=open.at({"A.+","A.-","W+","W-"});
        const auto& az=open.at({"A.+","W+","W-","Z"});
        if (2*aa[0]!=-az[0] || 2*(aa[1]+aa[2])!=-az[1]-az[2] ||
            az!=open.at({"A.-","W+","W-","Z"}))
            throw std::invalid_argument("Inconsistent neutral open pairings");
        c0=get(a.exact(2*aa[0]));
        c1=get(a.exact(2*(aa[1]+aa[2])));
    }

    template<bool Dyadic=false>
    jet project(Ch ch,const loop_sewing::species& legs,S s,bool parallel=false,
                bool slope=false) const {
        using radial=ew_detail::radial<exact_rules,Dyadic>;
        using P=ew_detail::product<S>;
        const S D=get(a.atom("D")),v=get(ends.v);
        const P el=P::symbol(ew_detail::EL);
        jet sum{};
        plan.for_each_cycle(legs,[&](const loop_sewing::cycle& c) {
            if (c.closed_fermion) return true;
            const auto& u=sm.particle(c.corners.back().next).name;
            const auto& r=sm.particle(c.corners.front().next).name;
            const S weight=unit*get(a.exact(mpq_class(1,c.symmetry_divisor)));
            auto local=[&](S x){sum=sum+jet{weight*x,0};};
            const bool single=c.corners.size()==1;
            if (Dyadic && single) return true; // no external momentum on a tadpole
            if (!single && c.corners.size()!=2) throw std::logic_error("Invalid two-end product");
            if (ch==Ch::hh) {
                if (u!=r) throw std::invalid_argument("Unexpected mixed scalar closure");
                if (u=="h") {
                    if (single) local(get(ends.scalar(4))*tadpole(a,h));
                    else sum=sum+weight*sq(get(ends.scalar(3)))*radial(a,h,h,s,slope).t.B[0];
                } else {
                    const auto m=sq(get(ends.mass(u))),coupling=get(ends.vector_higgs(u));
                    if (single) local((D-1)*coupling*tadpole(a,m)/v);
                    else {
                        const radial pair(a,m,m,s,slope);
                        const auto ll=P::symbol(ew_detail::X)-m,rr=P::symbol(ew_detail::Y)-m;
                        const auto lr=pair.half*(0-P::symbol(ew_detail::S)-ll-rr);
                        sum=sum+weight*sq(coupling)*(D*pair.t.B[0]+
                            pair.close((1/m)*(ll+rr)+(1/(m*m))*square(lr),false));
                    }
                }
            } else if (u=="h" || r=="h") {
                const auto coupling=get(ends.vector_higgs(ch==Ch::ww?"W+":"Z"));
                if (single) local(coupling*tadpole(a,h)/v);
                else {
                    const auto m=ch==Ch::ww?w:z;
                    sum=sum+weight*sq(coupling)*radial(a,m,h,s,slope).close(1+(1/m)*square(el),parallel);
                }
            } else {
                const S neutral=ch==Ch::aa?e*e:ch==Ch::az?e*g:g*g;
                if (single) {
                    const auto m=sq(get(ends.mass(u)));
                    const S k=ch!=Ch::ww?2*neutral:u=="W+"?e*e+g*g:2*(u=="Z"?g*g:e*e);
                    local(k*(c0*(D-1)+c1*(1-1/D))*tadpole(a,m));
                } else {
                    if (u!="W+" && r!="W+") throw std::invalid_argument("Missing charged link");
                    const auto m=sq(get(ends.mass(u=="W+"?r:u)));
                    const S k=ch==Ch::ww?(m==0?e*e:g*g):neutral;
                    sum=sum+weight*k*cyclic(radial(a,w,m,s,slope),parallel);
                }
            }
            return true;
        });
        return sum;
    }

    struct variations { S de,ds,dc,dv,dz,dW; };
    variations on_shell(bool external_w) const {
        const S de=real(project(Ch::aa,{"A.+","A.-"},0,false,true).slope)/2
                   +sw/cw*real(project(Ch::az,{"A.+","Z"},0).value)/z;
        const auto charged=project(Ch::ww,{"W+","W-"},w,false,external_w);
        const S dw=real(charged.value),dz=real(project(Ch::zz,{"Z","Z"},z).value);
        const S dc=(dw/w-dz/z)/2,ds=-cw*cw*dc/(sw*sw),dv=dw/(2*w)+ds-de;
        return {de,ds,dc,dv,dz,external_w?-real(charged.slope):S(0)};
    }

    pair_detail::regular_dressing<S> factors(S s) const {
        const loop_sewing::species aa{"A.+","A.-"},az{"A.+","Z"},zz{"Z","Z"},hh{"h","h"};
        const auto [de,ds,dc,dv,dz,dW]=on_shell(false);
        return pair_detail::regular(s,z,h,sw/cw,de,ds,dc,dv,dz,
            project<true>(Ch::aa,aa,s).value,project<true>(Ch::az,az,s).value,project(Ch::zz,zz,s).value,
            project<true>(Ch::zz,zz,s).value,project(Ch::hh,hh,s).value-real(project(Ch::hh,hh,h).value));
    }
};
} // namespace

ww_detail::neutral_shifts<S> ww_detail::neutral_variations(Algebra& a,const model& sm,
                                                            const std::string& beam,S s) {
    const boson_ends b(a,sm);
    const auto ct=b.on_shell(true);
    const auto lepton=sew_fermion(sm,beam,fermion_sector::full);
    auto read=[&](const amp_expression& x){return S(a,validation_detail::import_expression(a,x));};
    return {ct.de,ct.ds,ct.dW,b.project<true>(Ch::aa,{"A.+","A.-"},s).value,
            b.project<true>(Ch::az,{"A.+","Z"},s).value,b.project(Ch::zz,{"Z","Z"},s).value-ct.dz,
            b.project(Ch::hh,{"h","h"},s).value-b.real(b.project(Ch::hh,{"h","h"},b.h).value),
            read(lepton.left_ct),read(lepton.right_ct),read(lepton.mass_ct)};
}

photon_detail::scalar ww_detail::current_shift(Algebra& a,const model& sm,const std::string& beam) {
    const auto ct=boson_ends(a,sm).on_shell(true);
    const auto lepton=sew_fermion(sm,beam,fermion_sector::full);
    const S residue(a,validation_detail::import_expression(a,lepton.left_ct));
    // The two ends each carry g and half of each external field shift.
    // The closed-fermion part of the bosonic shifts belongs to sew_ww_closed.
    return 2*(ct.de-ct.ds)+ct.dW+residue;
}

weak_pair_expression sew_pair_weak(const model& sm,const std::string& beam,const std::string& field,
                                   std::array<int,4> helicity) {
    return pair_detail::pairing{sm,beam,field,helicity}.weak();
}

weak_pair_expression pair_detail::pairing::weak() const {
    for (int sign:helicity) if (sign!=1 && sign!=-1)
        throw std::invalid_argument("Expected twice-helicities +1 or -1");
    Algebra a(&sm.algebra());
    auto get=[&](Id i){return S(a,i);};
    auto read=[&](const amp_expression& x){return get(validation_detail::import_expression(a,x));};
    auto shifts=[&](const std::string& f) {
        const auto ct=sew_fermion(sm,f,fermion_sector::weak);
        return pair_detail::end_shift<S>{read(ct.left_ct),read(ct.right_ct),read(ct.mass_ct)};
    };
    const ordered_spin lines(*this,a);
    const auto& s=lines.k.s;
    const auto& spin=lines.spin;
    const auto p=spin.vertices();
    const S bos=boson_ends(a,sm).factors(s).total(p);
    const S ext=pair_detail::external_ends(spin,shifts(beam),shifts(field));
    const S box=read(boxes().loop.total);
    const S fv=read(fermion_vertices().loop.continued);
    const S bv=read(boson_vertices().loop.continued);
    const S closed=read(this->closed().loop);
    auto expr=[&](S x){
        const auto& n=sm.particle(beam).mass;
        const auto& m=sm.particle(field).mass;
        return amp_expression(a,x.get(a),{n,n,m,m});
    };
    return {expr(p.tree),expr(bos),expr(ext),expr(box),expr(fv),expr(bv),expr(closed),
            expr(bos+ext+box+fv+bv+closed)};
}
pair_detail::bridge_factors pair_detail::boson_transfer(Algebra& a,const model& sm,S t) {
    const boson_ends b(a,sm);
    const auto ct=b.on_shell(false);
    const S dg=2*(ct.de-ct.ds),dw=2*b.w*(ct.dv+ct.de-ct.ds);
    const loop_sewing::species ww{"W+","W-"};
    return {dg,b.project(Ch::ww,ww,t).value-dw,b.project<true>(Ch::ww,ww,t).value};
}

exchange_detail::projection exchange_detail::closed_bosons(
        Algebra& a,const model& sm,Id transfer) {
    const boson_ends x(a,sm);
    const S s(a,transfer);
    const loop_sewing::species zz{"Z","Z"},ww{"W+","W-"},hh{"h","h"};
    const S z=x.real(x.project(Ch::zz,zz,x.z).value);
    const S w=x.real(x.project(Ch::ww,ww,x.w).value);
    const S h=x.real(x.project(Ch::hh,hh,x.h).value);
    return {x.project<true>(Ch::aa,{"A.+","A.-"},s).value.get(a),
            x.project<true>(Ch::az,{"A.+","Z"},s).value.get(a),
            (x.project(Ch::zz,zz,s).value-z).get(a),
            x.project<true>(Ch::zz,zz,s).value.get(a),
            (x.project(Ch::ww,ww,s).value-w).get(a),
            x.project<true>(Ch::ww,ww,s).value.get(a),
            (x.project(Ch::hh,hh,s).value-h).get(a)};
}
} // namespace hepcat::sm_loop
