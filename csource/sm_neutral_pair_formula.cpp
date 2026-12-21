#include "sm_pair_ordered.hpp"
#include "sm_neutral_pair.hpp"
#include "sm_pair_vertex_projection.hpp"
#include "sm_pair_weak_inputs.hpp"
#include "sm_pair_virtual_spin.hpp"

namespace hepcat::sm_loop {
neutral_pair_expression sew_neutral_pair(const model& sm,const std::string& beam,
                                         const std::string& field,std::array<int,4> h) {
    return pair_detail::pairing{sm,beam,field,h}.neutral();
}

neutral_pair_expression pair_detail::pairing::neutral() const {
    const auto& h=helicity;
    for (int i:h) if (i!=1 && i!=-1)
        throw std::invalid_argument("Expected twice-helicities +1 or -1");
    if (sm.is_feynman() || sm.has_sewing_flags() || sm.particle(beam).mass!="0")
        throw std::invalid_argument("Expected an elementary model and a neutral lepton beam");
    using S=photon_detail::scalar;
    Algebra a(&sm.algebra());
    const S s(a,a.atom("LoopS")),z(a,a.atom("LoopCosTheta"));
    const auto k=pair_detail::weak_inputs(sm,beam,field,a,s,[&](Id i){return S(a,i);},isolate);
    const auto& m=sm.particle(field).mass;
    auto expr=[&](Id id){return amp_expression(a,id,{"0","0",m,m});};
    const auto zero=expr(a.integer(0));
    if (h[0]!=-1 || h[1]!=1 || (m=="0" && (h[2]!=-1 || h[3]!=1)))
        return {zero,zero,zero,zero};

    auto w=weak();
    if (m=="0") return {std::move(w.born),zero,w.loop,w.loop};

    // No photon ends on the incident line. The only additional open
    // electromagnetic term dresses the massive outgoing pair.
    const auto p=pair_detail::virtual_spin<S>(k,z,h).vertices();
    if (p.tree.get(a)!=validation_detail::import_expression(a,w.born))
        throw std::logic_error("Inconsistent weak and photon Born projections");
    const S pi(a,a.atom("Pi"));
    const auto g=k.final_charge*k.final_charge/(16*pi*pi)*
                 photon_detail::attach_moments(a,sew_pair_vertex(),p.second_moments,k.m,s);
    const auto total=a.add({validation_detail::import_expression(a,w.loop),g.get(a)});
    return {std::move(w.born),expr(g.get(a)),std::move(w.loop),expr(total)};
}
} // namespace hepcat::sm_loop
