#include "sm_ww_outgoing_kernel.hpp"

namespace hepcat::sm_loop {
ww_outgoing_expression sew_ww_outgoing(const model& sm,const std::string& beam,ww_spins h) {
    using namespace ww_detail;
    using S=photon_detail::scalar;
    Algebra a(&sm.algebra());
    auto get=[&](Id id){return S(a,id);};
    const auto s=get(a.atom("LoopS")),z=get(a.atom("LoopCosTheta")),pi=get(a.atom("Pi"));
    const auto k=current_inputs<S>(sm,beam,weak_partner(sm,beam),a,get);
    const point<S> v(k,s,z,h);
    const auto paths=outgoing_paths<S>(sm,a,get);
    auto moment=[&](const auto& inv,const auto& masses,unsigned,pair_indices index,bool dual,unsigned d) {
        std::vector<Id> args(2*index[0],a.integer(-1));
        for (unsigned i=1;i<masses.size();++i)
            args.insert(args.end(),index[i],a.integer(i));
        if (args.size()<2) args.resize(2,a.integer(0));
        for (auto x:inv) args.push_back(x.get(a));
        for (auto x:masses) args.push_back(x.get(a));
        const auto head=masses.size()==2?"LoopPairB":"LoopPairC";
        S result=get(a.call(head,args));
        for (unsigned i=0;i<d;++i) result=result*(dual?S(4):get(a.atom("D")));
        return result;
    };
    const outgoing_factors<S,S> factors(paths,s,k.mw*k.mw,1/(16*pi*pi),moment);
    ww_outgoing_terms<S> o{};
    factors.fill(o,v);
    const auto& n=sm.particle(beam).mass;
    const auto& m=sm.particle("W+").mass;
    auto expr=[&](S x){return amp_expression(a,x.get(a),{n,n,m,m});};
    auto term=[&](ww_vertex<S> x){return ww_vertex<amp_expression>{expr(x.projected),expr(x.full)};};
    return {{term(o.photon),term(o.weak),term(o.mixed),term(o.pair),term(o.single),expr(o.loop)},
             expr(v.born)};
}
} // namespace hepcat::sm_loop
