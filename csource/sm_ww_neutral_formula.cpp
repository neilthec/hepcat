#include "sm_ww_neutral_kernel.hpp"

namespace hepcat::sm_loop {
ww_neutral_expression sew_ww_neutral(const model& sm,const std::string& beam,ww_spins h) {
    using namespace ww_detail;
    using S=photon_detail::scalar;
    Algebra a(&sm.algebra());
    auto get=[&](Id id){return S(a,id);};
    const auto s=get(a.atom("LoopS")),z=get(a.atom("LoopCosTheta")),pi=get(a.atom("Pi"));
    const auto k=current_inputs<S>(sm,beam,weak_partner(sm,beam),a,get);
    const point<S> v(k,s,z,h);
    const neutral_paths<S> paths(sm,beam,a,get);
    const auto shifts=neutral_variations(a,sm,beam,s);
    auto integral=[&](const std::vector<S>& inv,const std::vector<S>& masses,int i,int j) {
        if (masses.size()==1) return get(a.call("LoopTadpole",{masses.front().get(a)}));
        std::vector<Id> args{a.integer(i),a.integer(j)};
        for (auto x:inv) args.push_back(x.get(a));
        for (auto x:masses) args.push_back(x.get(a));
        return get(a.call(masses.size()==2?"LoopPairB":"LoopPairC",args));
    };
    ww_neutral_terms<S> o{};
    neutral_sew(o,k,v,z,h,paths,shifts,1/(16*pi*pi),integral,[](S x){return x;});
    const auto& n=sm.particle(beam).mass;
    const auto& m=sm.particle("W+").mass;
    auto expr=[&](S x){return amp_expression(a,x.get(a),{n,n,m,m});};
    auto term=[&](ww_vertex<S> x){return ww_vertex<amp_expression>{expr(x.projected),expr(x.full)};};
    return {{term(o.fermion),term(o.boson),term(o.photon),expr(o.bosonic),expr(o.external),
             expr(o.loop)},expr(v.born),expr(v.photon+v.z+v.higgs)};
}
} // namespace hepcat::sm_loop
