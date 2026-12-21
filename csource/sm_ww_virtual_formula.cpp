#include "sm_ww_virtual.hpp"
#include "sm_ww_box_kernel.hpp"
#include "sm_ww_neutral.hpp"
#include "sm_ww_outgoing.hpp"

namespace hepcat::sm_loop {
ww_virtual_expression sew_ww_virtual(const model& sm,const std::string& beam,ww_spins h) {
    using namespace ww_detail;
    using S=photon_detail::scalar;
    Algebra a(&sm.algebra());
    auto get=[&](Id id){return S(a,id);};
    const auto s=get(a.atom("LoopS")),z=get(a.atom("LoopCosTheta")),pi=get(a.atom("Pi"));
    const auto k=current_inputs<S>(sm,beam,weak_partner(sm,beam),a,get);
    const point<S> v(k,s,z,h);
    const auto paths=box_paths<S>(sm,beam,a,get);
    auto moment=[&](const auto& inv,const auto& masses,unsigned,bool dual,unsigned d,
                    unsigned traces,unsigned linear,const auto& products) {
        // Integral of (k.k)^traces times linear factors. The flag
        // distinguishes a continued spin sum from the dual projection.
        std::vector<Id> args{a.integer(masses.size()),a.integer(dual?0:1),
                             a.integer(traces),a.integer(linear)};
        for (auto x:inv) args.push_back(x.get(a));
        for (auto x:masses) args.push_back(x.get(a));
        for (auto x:products) args.push_back(x.get(a));
        S value=get(a.call("LoopPairMoment",args));
        for (unsigned i=0;i<d;++i) value=value*(dual?S(4):get(a.atom("D")));
        return value;
    };
    const auto parts=box_products<S,std::vector<Id>>(paths,k,s,z,h,v,1/(16*pi*pi),moment,
        [&](std::vector<Id>& terms,S x){terms.push_back(x.get(a));});
    const auto& n=sm.particle(beam).mass;
    const auto& m=sm.particle("W+").mass;
    auto expr=[&](Id x){return amp_expression(a,x,{n,n,m,m});};
    std::vector<Id> boxes;
    for (int i:{1,3,5,7}) boxes.push_back(a.add(parts[i]));
    const Id all=a.add(boxes);
    std::vector<Id> terms{all};
    auto add=[&](const amp_expression& x){terms.push_back(validation_detail::import_expression(a,x));};
    add(sew_ww_closed(sm,beam,h).loop);
    add(sew_ww_current(sm,beam,h).loop);
    add(sew_ww_neutral(sm,beam,h).loop);
    add(sew_ww_outgoing(sm,beam,h).loop);
    const Id sum=a.add(terms);
    auto part=[&](unsigned i){
        return ww_vertex<amp_expression>{expr(a.add(parts[2*i])),expr(boxes[i])};
    };
    return {{part(0),part(1),part(2),part(3),expr(all),expr(sum)},expr(v.born.get(a))};
}
} // namespace hepcat::sm_loop
