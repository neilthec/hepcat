#include "sm_ww_current_kernel.hpp"

namespace hepcat::sm_loop {
ww_current_expression sew_ww_current(const model& sm,const std::string& beam,ww_spins h) {
    using namespace ww_detail;
    using S=photon_detail::scalar;
    Algebra a(&sm.algebra());
    auto get=[&](Id id){return S(a,id);};
    const auto s=get(a.atom("LoopS")),z=get(a.atom("LoopCosTheta")),pi=get(a.atom("Pi"));
    const auto name=weak_partner(sm,beam);
    const auto k=current_inputs<S>(sm,beam,name,a,get);
    const auto paths=current_paths(sm,beam,name,a,k,get);
    const point<S> v(k,s,z,h);
    const auto t=transfer(s,z,k.mass,k.mw);
    ww_current_terms<S> o{};
    o.partner={v.nu*projected_partner_factor(a,sm,name,t),v.nu*partner_factor(a,sm,name,t)};
    o.shifts=v.nu*current_shift(a,sm,beam);
    auto integral=[&](const routing<S>& route,int mask,int i,int j){
        return route.integral(mask,[&](std::vector<S> inv,std::vector<S> masses) {
            if (masses.size()==1) return get(a.call("LoopTadpole",{masses.front().get(a)}));
            std::vector<Id> args{a.integer(i),a.integer(j)};
            for (auto x:inv) args.push_back(x.get(a));
            for (auto x:masses) args.push_back(x.get(a));
            return get(a.call(masses.size()==2?"LoopPairB":"LoopPairC",args));
        });
    };
    ww_detail::sew(o,k,v,z,h,paths,1/(16*pi*pi),integral,[](S x){return x;});
    const auto& n=sm.particle(beam).mass;
    const auto& m=sm.particle("W+").mass;
    auto expr=[&](S x){return amp_expression(a,x.get(a),{n,n,m,m});};
    auto term=[&](ww_vertex<S> x){return ww_vertex<amp_expression>{expr(x.projected),expr(x.full)};};
    return {{term(o.fermion),term(o.charged),term(o.neutral),term(o.scalar),term(o.photon),
             term(o.partner),expr(o.shifts),expr(o.loop)},expr(v.born),expr(v.nu)};
}
} // namespace hepcat::sm_loop
