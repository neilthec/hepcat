#include "sm_ww_outgoing_kernel.hpp"

namespace hepcat::sm_loop {
namespace {
using R=long double;
using V=ct_value;
using namespace ww_detail;
}
struct ww_outgoing::data {
    input<R> k;
    std::vector<final_cycle<R>> paths;
    R scale;
    data(const model& sm,const std::string& beam,ew_inputs in):scale(in.scale) {
        Algebra a(&sm.algebra());
        validation::parameters pars;
        for (const auto& [key,value]:symbolic::bindings(sm,in)) pars[key]=value;
        auto get=[&](Id i) {
            const auto v=validation::evaluate_scalar(a,i,pars);
            if (v.imag()!=0 || !std::isfinite(v.real())) throw std::invalid_argument("Expected real inputs");
            return v.real();
        };
        k=current_inputs<R>(sm,beam,weak_partner(sm,beam),a,get);
        paths=outgoing_paths<R>(sm,a,get);
    }
};
ww_outgoing::ww_outgoing(const model& sm,const std::string& beam,ew_inputs in)
    :p(std::make_shared<data>(sm,beam,in)) {}
ww_outgoing_result::spin ww_outgoing_result::helicity(ww_spins h) const {
    return amplitudes.at(ww_detail::index(h));
}

ww_outgoing_result ww_outgoing::evaluate(R s,R z) const {
    const auto& k=p->k;
    if (!(s>4*std::max(k.mw*k.mw,k.mass*k.mass) && std::isfinite(s) && std::abs(z)<1) ||
        s==k.mh*k.mh || s==k.mz*k.mz)
        throw std::invalid_argument("Expected nonresonant W pair production at an interior angle");
    std::map<std::pair<std::vector<R>,std::vector<R>>,pair_moments> cache;
    auto integral=[&](const auto& inv,const auto& m,unsigned r,pair_indices a,bool dual,unsigned d) {
        auto& t=cache[{inv,m}];
        if (t.rank<r) t=tensor_moments(inv,m,p->scale,r);
        const auto& v=t.at(a);
        if (v.double_pole!=V::number{}) throw std::domain_error("Unexpected outgoing double pole");
        const R angular=dual?0:d/2.L;
        return std::ldexp(1.L,2*d)*V{{},v.uv,v.ir,v.finite-angular*(v.uv+v.ir)};
    };
    const R norm=1/(16*std::acos(-1.L)*std::acos(-1.L));
    const outgoing_factors<R,V> factors(p->paths,s,k.mw*k.mw,norm,integral);
    ww_outgoing_result result{};
    for (int i:{-1,1}) for (int j:{-1,1}) for (int l:{-2,0,2}) for (int r:{-2,0,2}) {
        const ww_spins h{i,j,l,r};
        const point<R> v(k,s,z,h);
        auto& o=result.amplitudes[ww_detail::index(h)];
        o.born=v.born;
        factors.fill(o,v);
        result.born+=v.born*v.born/4;
        auto collect=[&](V& dest,V x){
            if (!std::isfinite(std::abs(x.uv)+std::abs(x.ir)+std::abs(x.finite)))
                throw std::domain_error("Nonfinite outgoing W vertex");
            dest=dest+(v.born/2)*x;
        };
        for (auto member:outgoing_groups<V>()) {
            collect((result.*member).projected,(o.*member).projected);
            collect((result.*member).full,(o.*member).full);
        }
        collect(result.loop,o.loop);
    }
    return result;
}
} // namespace hepcat::sm_loop
