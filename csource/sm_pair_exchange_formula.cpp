#include "sm_pair_exchange.hpp"
#include "sm_pair_charged_bridge.hpp"
#include "sm_pair_ordered.hpp"
#include "sm_pair_weak_inputs.hpp"
#include "loop_sewing.hpp"

namespace hepcat::sm_loop {
namespace {
using S=photon_detail::scalar;

// For four left-handed massless ends there is a single external bracket
// product. Swapping the two antifermion slots reverses its sign. The
// exchange sign from the open lines cancels that minus. The remaining
// coefficient is crossed by s <-> t, with s(1+z) = -2u unchanged.
struct chiral_crossing {
    Algebra& a;
    std::map<Id,Id> memo;
    explicit chiral_crossing(Algebra& arena):a(arena) {
        const S s(a,a.atom("LoopS")),z(a,a.atom("LoopCosTheta"));
        const auto t=s*(z-1)/2;
        memo.emplace(s.get(a),t.get(a));
        memo.emplace(z.get(a),(1+2*s/t).get(a));
    }
    Id apply(Id id) {
        if (auto it=memo.find(id);it!=memo.end()) return it->second;
        auto n=a.node(id);
        if (n.args.empty() || n.head=="ModelParameter") return id;
        // Reduce a squared root before evaluating spacelike invariants.
        // This exact identity keeps the tensor arguments strictly real.
        if (n.head=="Power" && n.args[1]==a.integer(2)) {
            const auto root=a.node(n.args[0]);
            if (root.head=="Power" && root.args[1]==a.exact(mpq_class(1,2)))
                return memo[id]=apply(root.args.front());
        }
        for (auto& x:n.args) x=apply(x);
        return memo[id]=a.call(n.head,n.args);
    }
};
} // namespace

exchange_pair_expression sew_exchange_pair(const model& sm,const std::string& beam,
                                           const std::string& field,std::array<int,4> h) {
    for (int i:h) if (i!=1 && i!=-1)
        throw std::invalid_argument("Expected twice-helicities +1 or -1");
    if (beam!=field) return pair_detail::charged_exchange(sm,beam,field,h);
    const auto& f=sm.particle(beam);
    if (sm.is_feynman() || sm.has_sewing_flags() || f.name!=beam ||
        f.spin2!=1 || f.color!=1 || f.mass!="0")
        throw std::invalid_argument("Expected a repeated neutral lepton pair");
    Algebra a(&sm.algebra());
    auto expr=[&](Id id){return amp_expression(a,id,{"0","0","0","0"});};
    if (h!=std::array<int,4>{-1,1,-1,1}) {
        const auto zero=expr(a.integer(0));
        return {zero,zero,zero,zero,zero,zero};
    }
    auto w=pair_detail::pairing{sm,beam,field,h,true}.neutral();
    const auto b=validation_detail::import_expression(a,w.born);
    const auto v=validation_detail::import_expression(a,w.loop);
    chiral_crossing crossing(a);
    const auto bx=crossing.apply(b),vx=crossing.apply(v);
    return {std::move(w.born),expr(bx),expr(a.add({b,bx})),
            std::move(w.loop),expr(vx),expr(a.add({v,vx}))};
}
} // namespace hepcat::sm_loop
