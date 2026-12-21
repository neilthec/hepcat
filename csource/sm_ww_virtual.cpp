#include "sm_ww_virtual.hpp"
#include "sm_ww_box_kernel.hpp"
#include "sm_contracted_moments.hpp"
#include "sm_ww_neutral.hpp"
#include "sm_ww_outgoing.hpp"

namespace hepcat::sm_loop {
namespace {
using namespace ww_detail;
using R=long double;
using V=ct_value;
}
struct ww_virtual::data {
    input<R> k;
    std::vector<open_cycle::path<R>> paths;
    R scale;
    closed_ww closed;
    ww_current charged;
    ww_neutral neutral;
    ww_outgoing outgoing;
    data(const model& sm,const std::string& beam,ew_inputs in)
        :scale(in.scale),closed(sm,beam,in),charged(sm,beam,in),neutral(sm,beam,in),outgoing(sm,beam,in) {
        Algebra a(&sm.algebra());
        validation::parameters pars;
        for (const auto& [key,value]:symbolic::bindings(sm,in)) pars[key]=value;
        auto get=[&](Id i) {
            const auto v=validation::evaluate_scalar(a,i,pars);
            if (v.imag()!=0 || !std::isfinite(v.real())) throw std::invalid_argument("Expected real inputs");
            return v.real();
        };
        k=current_inputs<R>(sm,beam,weak_partner(sm,beam),a,get);
        paths=box_paths<R>(sm,beam,a,get);
    }
};
ww_virtual::ww_virtual(const model& sm,const std::string& beam,ew_inputs in)
    :p(std::make_shared<data>(sm,beam,in)) {}
ww_virtual_result::spin ww_virtual_result::helicity(ww_spins h) const {
    return amplitudes.at(ww_detail::index(h));
}
ww_virtual_result ww_virtual::evaluate(R s,R z) const {
    const auto& k=p->k;
    const auto closed=p->closed.evaluate(s,z);
    const auto charged=p->charged.evaluate(s,z);
    const auto neutral=p->neutral.evaluate(s,z);
    const auto outgoing=p->outgoing.evaluate(s,z);
    ww_virtual_result result{};
    result.born=closed.born;
    std::map<std::pair<std::vector<R>,std::vector<R>>,pair_moments> cache;
    auto lookup=[&](const auto& inv,const auto& m,unsigned rank)->const pair_moments& {
        auto& table=cache[{inv,m}];
        if (table.rank<rank) table=tensor_moments(inv,m,p->scale,rank);
        return table;
    };
    auto moment=[&](const auto& inv,const auto& m,unsigned rank,bool dual,unsigned d,
                    unsigned traces,unsigned linear,const auto& products) {
        auto value=contract(lookup,inv,m,rank,dual,traces,linear,products);
        if (!dual) value.finite-=d/2.L*(value.uv+value.ir);
        return std::ldexp(1.L,2*d)*value;
    };
    const R norm=1/(16*std::acos(-1.L)*std::acos(-1.L));
    for (int i:{-1,1}) for (int j:{-1,1}) for (int l:{-2,0,2}) for (int r:{-2,0,2}) {
        const ww_spins h{i,j,l,r};
        const point<R> v(k,s,z,h);
        auto& o=result.amplitudes[ww_detail::index(h)];
        o.born=v.born;
        const auto parts=box_products<R,V>(p->paths,k,s,z,h,v,norm,moment,
                                           [](V& a,V x){a=a+x;});
        auto collect=[&](V& sum,V x) {
            if (!std::isfinite(std::abs(x.uv)+std::abs(x.ir)+std::abs(x.finite)))
                throw std::domain_error("Nonfinite virtual term");
            sum=sum+(v.born/2)*x;
        };
        using member=ww_virtual_terms<V>;
        unsigned jpart=0;
        for (auto field:{&member::one,&member::two,&member::three,&member::contact}) {
            auto& x=o.*field;
            x.projected=parts[jpart++];
            x.full=parts[jpart++];
            collect((result.*field).projected,x.projected);
            collect((result.*field).full,x.full);
            o.boxes=o.boxes+x.full;
        }
        o.loop=closed.helicity(h).loop+charged.helicity(h).loop+
               neutral.helicity(h).loop+outgoing.helicity(h).loop+o.boxes;
        collect(result.boxes,o.boxes);
        collect(result.loop,o.loop);
    }
    return result;
}
} // namespace hepcat::sm_loop
