#include "sm_pair_ordered_spin.hpp"
#include "sm_massive_exchange.hpp"
#include "sm_pair_charged_bridge.hpp"
#include "sm_pair_ordered.hpp"
#include "sm_pair_closed.hpp"
#include "sm_pair_weak_inputs.hpp"
#include "sm_ww_kernel.hpp"
#include "sm_pair_dressing.hpp"
#include "sm_pair_photon_algebra.hpp"
#include "loop_sewing.hpp"
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace hepcat::sm_loop {
namespace {
using R=long double;
using V=ct_value;
using S=photon_detail::scalar;
using Ch=ew_channel;
constexpr auto fermions=ew_sector::fermions;

using pair_detail::project;

R open_point(const ew_inputs& in) {
    R m=std::max(in.mz,in.mh);
    for (auto x:in.masses) {
        if (!(x>0 && std::isfinite(x)))
            throw std::invalid_argument("Thomson charge requires positive charged fermion masses");
        m=std::max(m,x);
    }
    return 9*m*m;
}

struct evaluation {
    two_mass_evaluator k;
    pair_detail::regular_dressing<V> coefficients;
    closed_pair_result at(R z) const {
        if (!(std::abs(z)<1)) throw std::invalid_argument("Require an interior polar cosine");
        closed_pair_result out{};
        for (int j=0;j<16;++j) {
            if (!pair_detail::active_weak_spin(k,j)) continue;
            std::array<int,4> h;
            for (unsigned l=0;l<4;++l) h[l]=(j&(8>>l))?1:-1;
            const auto p=pair_detail::virtual_spin<R>(k,z,h).vertices();
            const auto x=project(coefficients.diagnostic,p);
            const V total=coefficients.total(p);
            out.amplitudes[j]={p.tree,x.photon,x.mixing,x.weak,x.longitudinal,x.higgs,total};
            const R weight=2*k.weight*p.tree;
            out.born+=k.weight*p.tree*p.tree;
            auto collect=[&](V& sum,const V& v) {
                sum.uv+=weight*v.uv.real();
                sum.ir+=weight*v.ir.real();
                sum.finite+=weight*v.finite.real();
            };
            collect(out.photon,x.photon);
            collect(out.mixing,x.mixing);
            collect(out.weak,x.weak);
            collect(out.longitudinal,x.longitudinal);
            collect(out.higgs,x.higgs);
            collect(out.loop,total);
        }
        return out;
    }
};
} // namespace

struct closed_pair::data {
    two_mass_evaluator base;
    electroweak ew;
    ew_constants ct;
    data(const model& sm,const std::string& beam,const std::string& field,ew_inputs in)
        :base(pair_detail::weak_base(sm,beam,field,open_point(in),in)),
         ew(sm,in),ct(ew.on_shell(fermions)) {}

    evaluation at(R s) const {
        auto k=base;
        k.s=s;
        pair_detail::require_weak_region(k);
        const auto& in=ew.inputs();
        const R c=in.mw/in.mz;
        const R tanw=std::sqrt((1-c)*(1+c))/c;
        auto value=[&](Ch ch){return ew.vector_coefficients(ch,s,fermions);};
        const auto zz=value(Ch::zz);
        auto d=[](ew_term t){return V::variation(t);};
        const auto factors=pair_detail::regular<V>(s,k.mz2,k.mh2,tanw,d(ct.charge),d(ct.sine),d(ct.cosine),
            d(ct.vev),d(ct.mz2),d(value(Ch::aa).dyad),d(value(Ch::az).dyad),
            d(zz.transverse),d(zz.dyad),d(ew.fermion_values(Ch::hh,s).transverse)-d(ct.mh2));
        const auto& f=factors.diagnostic;
        for (const auto& x:{f.photon,f.mixing,f.weak,f.longitudinal,f.higgs}) {
            if (!(std::isfinite(std::abs(x.finite)) && std::abs(x.uv)+std::abs(x.ir)<1.e-10L))
                throw std::runtime_error("Nonfinite or unsubtracted closed-pair coefficient");
        }
        return {k,factors};
    }
};

closed_pair::closed_pair(const model& sm,const std::string& beam,const std::string& field,ew_inputs in)
    :p(std::make_shared<data>(sm,beam,field,in)) {}

closed_pair_factors<V> closed_pair::factors(R s) const {return p->at(s).coefficients.diagnostic;}
closed_pair_result closed_pair::evaluate(R s,R z) const {return p->at(s).at(z);}
closed_pair_result::spin closed_pair_result::helicity(std::array<int,4> h) const {
    unsigned j=0;
    for (int sign:h) {
        if (sign!=1 && sign!=-1) throw std::invalid_argument("Expected twice-helicities +1 or -1");
        j=2*j+(sign>0);
    }
    return amplitudes[j];
}

namespace {
R flux(const two_mass_evaluator& k) {
    return std::sqrt((k.s-4*k.m*k.m)/(k.s-4*k.beam_mass*k.beam_mass))/(32*std::acos(-1.L)*k.s);
}
}

R closed_pair::born_rate(R s) const {
    auto k=p->base;
    k.s=s;
    pair_detail::require_weak_region(k);
    const R z=1/std::sqrt(3.L);
    if (k.beam_mass==0) {
        // The two-mass photon helper averages over both beam spins.
        // Use the same chiral projection as the weak interference here.
        const evaluation tree{k,{}};
        return flux(k)*(tree.at(-z).born+tree.at(z).born);
    }
    return flux(k)*(k.born(-z)+k.born(z));
}

R closed_pair::integrate(R s) const {
    // Every insertion depends on s alone. After the spin sum there are
    // at most two powers of the cosine, so two Gauss nodes suffice.
    const auto point=p->at(s);
    const R z=1/std::sqrt(3.L);
    return flux(point.k)*(point.at(-z).loop.finite.real()+point.at(z).loop.finite.real());
}
namespace {
// Preserve the same two open chiral ends used by electroweak::fermion,
// with exact model coefficients and unevaluated scalar moments. The
// integer contractions are the two diagonal and two mixed dyad traces.
struct symbolic_closure {
    Algebra& a;
    const model& sm;
    symbolic::inputs ends;
    loop_sewing::planner planner;
    S s,w,z,h,sw,cw,unit;
    S slope,zz,ww_pole,zz_pole,hh,hh_pole,ww_slope;
    S ww,ww_dyad,zz_dyad,aa_dyad,az_dyad;
    bool external_w,transfer_w;

    S get(Id i) const {return {a,i};}
    S real(S x) const {return get(a.call("LoopRealPart",{x.get(a)}));}
    S moment(int n,S x,S m,S r) const {
        return get(a.call("LoopB"+std::to_string(n),{x.get(a),m.get(a),r.get(a)}));
    }

    symbolic_closure(Algebra& ar,const model& table,S transfer,bool on_w=false,bool exchange_w=false)
        :a(ar),sm(table),ends(sm,a),planner(sm),s(transfer),external_w(on_w),transfer_w(exchange_w) {
        const auto mw=get(ends.mass("W+")),mz=get(ends.mass("Z")),mh=get(ends.mass("h"));
        w=mw*mw; z=mz*mz; h=mh*mh;
        sw=get(ends.v)*get(ends.e)/(2*mw);
        cw=mw/mz;
        const auto pi=get(a.atom("Pi"));
        unit=1/(16*pi*pi);
        close(Ch::aa,{"A.+","A.-"});
        close(Ch::az,{"A.+","Z"});
        close(Ch::zz,{"Z","Z"});
        close(Ch::ww,{"W+","W-"});
        close(Ch::hh,{"h","h"});
    }

    void close(Ch channel,const loop_sewing::species& legs) {
        planner.for_each_cycle(legs,[&](const loop_sewing::cycle& c){
            if (!c.closed_fermion) return true;
            if (c.corners.size()!=2) throw std::invalid_argument("Expected two fermion links");
            const auto& start=c.corners.back().next;
            const auto& x=sm.particle(start);
            const auto& y=sm.particle(c.corners.front().next);
            const bool reverse=channel==Ch::ww && x.name!=start;
            const auto& first=reverse?y:x;
            const auto& second=reverse?x:y;
            if (first.color!=second.color || (channel!=Ch::ww && first.name!=second.name))
                throw std::invalid_argument("Unsupported flavor or color on a neutral closure");
            const auto m=get(ends.mass(first.name)),n=get(ends.mass(second.name));
            const auto u=m*m,v=n*n;
            const auto coeff=unit*get(a.exact(mpq_class(first.color,c.symmetry_divisor)));
            const auto left=ends.coupling(first,second,legs[0]);
            const auto right=ends.coupling(second,first,legs[1]);
            const S l=get(left.first),r=get(left.second),L=get(right.first),Rr=get(right.second);
            if (channel==Ch::hh) {
                // The same real one-link moment occurs at s and at the
                // pole. It cancels before forming the scalar difference.
                auto part=[&](S t){return -2*coeff*l*L*(4*u-t)*moment(0,t,u,v);};
                hh=hh+part(s);
                hh_pole=hh_pole+part(h);
                return true;
            }
            const S k=4*coeff*(l*L+r*Rr),b=2*coeff*(l*Rr+r*L);
            auto along=[&](S t) {
                if (m.get(a)==n.get(a))
                    return -2*coeff*u*(l-r)*(L-Rr)*moment(0,t,u,v);
                return (b*m*n-k*u/2)*moment(0,t,u,v)-k*(v-u)*moment(1,t,u,v)/2;
            };
            auto dyad=[&](S t){return k*(moment(1,t,u,v)-moment(2,t,u,v));};
            auto trans=[&](S t){return along(t)+t*dyad(t);};
            switch(channel) {
            case Ch::aa:
                slope=slope+k*moment(0,0,u,v)/6;
                aa_dyad=aa_dyad+dyad(s);
                break;
            case Ch::az: az_dyad=az_dyad+dyad(s); break;
            case Ch::zz:
                zz=zz+trans(s);
                zz_dyad=zz_dyad+dyad(s);
                zz_pole=zz_pole+trans(z);
                break;
            case Ch::ww:
                ww_pole=ww_pole+trans(w);
                if (transfer_w) {
                    ww=ww+trans(s);
                    ww_dyad=ww_dyad+dyad(s);
                }
                if (external_w) {
                    auto prime=[&](int j) {
                        return get(a.call("LoopB"+std::to_string(j)+"Prime",
                                          {w.get(a),u.get(a),v.get(a)}));
                    };
                    // Differentiate both the radial moments and the
                    // explicit transfer in the transverse projection.
                    ww_slope=ww_slope+(b*m*n-k*u/2)*prime(0)-k*(v-u)*prime(1)/2
                        +k*(moment(1,w,u,v)-moment(2,w,u,v)+w*(prime(1)-prime(2)));
                }
                break;
            default: throw std::logic_error("Invalid vector channel");
            }
            return true;
        });
    }

    pair_detail::regular_dressing<S> factors() const {
        const S de=slope/2,dw=real(ww_pole),dz=real(zz_pole);
        const S dc=(dw/w-dz/z)/2,ds=-cw*cw*dc/(sw*sw),dv=dw/(2*w)+ds-de;
        return pair_detail::regular(s,z,h,sw/cw,de,ds,dc,dv,dz,aa_dyad,az_dyad,zz,zz_dyad,hh-real(hh_pole));
    }
};
} // namespace

photon_detail::scalar ww_detail::symbolic_shifts(Algebra& a,const model& sm,
                                                const input<S>& k,const point<S>& p) {
    const symbolic_closure c(a,sm,p.s,true);
    const S de=c.slope/2,dz=c.real(c.zz_pole),dw=c.real(c.ww_pole);
    const S ds=-c.cw*c.cw*(dw/c.w-dz/c.z)/(2*c.sw*c.sw);
    return p.dress(k,de,ds,-c.real(c.ww_slope),c.aa_dyad,c.az_dyad,c.zz-dz,c.hh-c.real(c.hh_pole));
}

closed_pair_expression sew_pair_closed(const model& sm,const std::string& beam,
                                       const std::string& field,std::array<int,4> helicity) {
    return pair_detail::pairing{sm,beam,field,helicity}.closed();
}

closed_pair_expression pair_detail::pairing::closed() const {
    for (int sign:helicity) if (sign!=1 && sign!=-1)
        throw std::invalid_argument("Expected twice-helicities +1 or -1");
    Algebra a(&sm.algebra());
    const ordered_spin lines(*this,a);
    const auto& s=lines.k.s;
    const auto p=lines.spin.vertices();
    const auto c=symbolic_closure(a,sm,s).factors();
    const auto x=project(c.diagnostic,p);
    auto expression=[&](S value) {
        const auto& n=sm.particle(beam).mass;
        const auto& m=sm.particle(field).mass;
        return amp_expression(a,value.get(a),{n,n,m,m});
    };
    return {expression(p.tree),expression(x.photon),expression(x.mixing),expression(x.weak),
            expression(x.longitudinal),expression(x.higgs),
            expression(c.total(p))};
}
pair_detail::bridge_factors pair_detail::matter_transfer(Algebra& a,const model& sm,S t) {
    const symbolic_closure c(a,sm,t,false,true);
    const S de=c.slope/2,dz=c.real(c.zz_pole),dw=c.real(c.ww_pole);
    const S ds=-c.cw*c.cw*(dw/c.w-dz/c.z)/(2*c.sw*c.sw),dg=2*(de-ds);
    return {dg,c.ww-dw,c.ww_dyad};
}

exchange_detail::projection exchange_detail::closed_fermions(
        Algebra& a,const model& sm,Id transfer) {
    const symbolic_closure x(a,sm,S(a,transfer),false,true);
    const auto z=x.real(x.zz_pole),w=x.real(x.ww_pole);
    return {x.aa_dyad.get(a),x.az_dyad.get(a),(x.zz-z).get(a),x.zz_dyad.get(a),
            (x.ww-w).get(a),x.ww_dyad.get(a),(x.hh-x.real(x.hh_pole)).get(a)};
}
} // namespace hepcat::sm_loop
