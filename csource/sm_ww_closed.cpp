#include "sm_ww_kernel.hpp"
#include "sm_pair_integrals.hpp"
#include "sm_pair_nlo.hpp"
#include "loop_integral.hpp"
#include <map>

namespace hepcat::sm_loop {
namespace {
using R=long double;
using V=ct_value;
using C=V::number;
using namespace ww_detail;
using Ch=ew_channel;
moments<V> triangle(R w,R s,R m,R n,R scale) {
    const auto t=pair_integrals({w,w,s},{m*m,n*n,m*m},scale,true);
    auto get=[](const pair_laurent& v,bool contracted=false) {
        if (v.double_pole!=C{} || v.ir!=C{}) throw std::domain_error("Unexpected singular W triangle");
        // A contracted pair straddles one external vector end.
        // Relative to its four-dimensional dyad contraction the factor
        // is (D-2)/2. Apply it before taking the finite part.
        return V{{},v.uv,v.ir,v.finite-(contracted?v.uv:C{})};
    };
    moments<V> r{};
    r.zero=get(t.scalar);
    r.metric=get(t.metric,true);
    for (int i=0;i<2;++i) {
        r.one[i]=get(t.vector[i]);
        r.metric_one[i]=get(t.metric_vector[i],true);
        for (int j=0;j<2;++j) r.two[i][j]=get(t.tensor[i][j]);
    }
    for (int i=0;i<4;++i) r.three[i]=get(t.cubic[i]);
    return r;
}
input<R> read(const model& sm,const std::string& beam,ew_inputs in) {
    Algebra a(&sm.algebra());
    validation::parameters pars;
    for (auto x:in.masses) if (!(x>0 && std::isfinite(x)))
        throw std::invalid_argument("Thomson charge requires nonzero charged fermion masses");
    for (const auto& [k,v]:symbolic::bindings(sm,in)) pars[k]=v;
    pars["Pi"]=std::acos(-1.L);
    return inputs<R>(sm,beam,a,[&](Id i) {
        const auto x=validation::evaluate_scalar(a,i,pars);
        if (x.imag()!=0 || !std::isfinite(x.real())) throw std::invalid_argument("Expected real model couplings");
        return x.real();
    });
}
} // namespace

struct closed_ww::data {
    input<R> k;
    electroweak ew;
    ew_constants ct;
    data(const model& sm,const std::string& beam,ew_inputs in)
        :k(read(sm,beam,in)),ew(sm,in),ct(ew.on_shell(ew_sector::fermions)) {}
};
closed_ww::closed_ww(const model& sm,const std::string& beam,ew_inputs in)
    :p(std::make_shared<data>(sm,beam,in)) {}

closed_ww_result::spin closed_ww_result::helicity(ww_spins h) const {
    return amplitudes.at(ww_detail::index(h));
}

namespace {
// All three denominators on each proper fermion cycle depend on
// the same pair mass and center-of-mass energy, independent of angle.
struct fixed_energy {
    const input<R>& k;
    const ew_constants& ct;
    R s;
    V aa_h,az_h,zz,hh;
    std::map<std::pair<R,R>,moments<V>> cache;
    fixed_energy(const input<R>& in,const electroweak& ew,const ew_constants& shifts,R transfer)
        :k(in),ct(shifts),s(transfer) {
        const R w=k.mw*k.mw;
        if (!(std::isfinite(s) && s>4*std::max(w,k.mass*k.mass)) ||
            s==k.mz*k.mz || s==k.mh*k.mh)
            throw std::invalid_argument("Expected open W phase space and nonresonant energy");
        auto b=[&](Ch channel){return V::variation(ew.fermion_values(channel,s).transverse);};
        aa_h=V::variation(ew.vector_coefficients(Ch::aa,s,ew_sector::fermions).dyad);
        az_h=V::variation(ew.vector_coefficients(Ch::az,s,ew_sector::fermions).dyad);
        zz=b(Ch::zz)-V::variation(ct.mz2);
        hh=b(Ch::hh)-V::variation(ct.mh2);
        for (const auto& f:k.paths) {
            auto [it,fresh]=cache.try_emplace(std::make_pair(f.m,f.n));
            if (fresh) it->second=triangle(w,s,f.m,f.n,ew.inputs().scale);
        }
    }
    closed_ww_result at(R cosine) const {
        if (!(std::abs(cosine)<1)) throw std::invalid_argument("Expected an interior polar cosine");
        closed_ww_result result{};
        for (int i:{-1,1}) for (int j:{-1,1}) for (int x:{-2,0,2}) for (int y:{-2,0,2}) {
            ww_spins h{i,j,x,y};
            const point<R> a(k,s,cosine,h);
            const auto shifts=a.dress(k,V::variation(ct.charge),V::variation(ct.sine),
                                      V::variation(ct.ww),aa_h,az_h,zz,hh);
            V triangles{};
            for (const auto& f:k.paths)
                triangles=triangles+join(a,f,cache.at({f.m,f.n}));
            const auto loop=shifts+triangles;
            if (!std::isfinite(std::abs(loop.finite)+std::abs(loop.uv)+std::abs(a.born)))
                throw std::runtime_error("Nonfinite W production amplitude");
            result.amplitudes[index(h)]={a.born,shifts,triangles,loop};
            result.born+=a.born*a.born/4;
            result.shifts=result.shifts+(a.born/2)*shifts;
            result.triangles=result.triangles+(a.born/2)*triangles;
            result.loop=result.loop+(a.born/2)*loop;
        }
        return result;
    }
};
} // namespace

closed_ww_result closed_ww::evaluate(R s,R cosine) const {
    return fixed_energy(p->k,p->ew,p->ct,s).at(cosine);
}

closed_ww_rate closed_ww::integrate(R s,unsigned order) const {
    if (order<8 || order>256) throw std::invalid_argument("Use order 8 through 256");
    const auto& k=p->k;
    const fixed_energy point(k,p->ew,p->ct,s);
    const R a=std::sqrt(s/4-k.mass*k.mass),b=std::sqrt(s/4-k.mw*k.mw);
    // -t = (a-b)^2 + 2ab(1-z). Resolve the forward neutrino pole
    // without a veto. Compute a-b without subtracting two large roots.
    const R d=(k.mw*k.mw-k.mass*k.mass)/(a+b);
    if (d==0) throw std::domain_error("The massless exchange reaches the angular endpoint");
    const R q=d*d/(2*a*b),log=std::log1p(2/q);
    const R flux=b/(32*std::acos(-1.L)*s*a);
    closed_ww_rate out{};
    for (auto [x,w]:loop_sewing::integral::unit_rule(order)) {
        const R offset=q*std::expm1(x*log);
        const auto v=point.at(1-offset);
        const R weight=w*flux*(q+offset)*log;
        out.born+=weight*v.born;
        out.interference+=weight*v.loop.finite.real();
    }
    return out;
}

ct_value evaluate_ww_expression(const amp_expression& form,const model& sm,ew_inputs in,R s,R cosine) {
    if (!(s>4*in.mw*in.mw)) throw std::invalid_argument("Expected open W phase space");
    return evaluate_pair_nlo_expression(form,sm,in,s,cosine);
}
} // namespace hepcat::sm_loop
