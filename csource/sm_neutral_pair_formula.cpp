#include "sm_pair_ordered_spin.hpp"
#include "sm_pair_partner_transfer.hpp"
#include "sm_open_line.hpp"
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
neutral_transfer_expression sew_neutral_transfer(const model& sm,const std::string& beam,
        const std::string& field,std::array<int,4> h) {
    using namespace pair_detail;
    using S=photon_detail::scalar;
    const auto& nu=sm.particle(beam);
    const auto& f=sm.particle(field);
    if (sm.is_feynman() || sm.has_sewing_flags() ||
        nu.spin2!=1 || nu.color!=1 || (nu.name==f.name && beam!=field) || f.spin2!=1 || f.mass=="0" ||
        (f.color!=1 && f.color!=3))
        throw std::invalid_argument("Expected elastic fermions without an annihilation pairing");
    for (int j:h) if (j!=1 && j!=-1)
        throw std::invalid_argument("Expected twice-helicities +1 or -1");
    Algebra a(&sm.algebra());
    auto expr=[&](Id id){return amp_expression(a,id,{nu.mass,f.mass,nu.mass,f.mass});};
    const auto zero=expr(a.integer(0));
    const bool chiral=nu.mass=="0";
    if (chiral && (h[0]!=(beam==nu.name?-1:1) || h[2]!=h[0]))
        return {zero,zero,zero,zero,zero};
    const pairing channel{sm,nu.name,f.name,h,true,true,field==f.name,false,
                          beam==nu.name?pairing::incident::particle:pairing::incident::antiparticle};
    const ordered_spin lines(channel,a);
    const auto& k=lines.k;
    const auto p=lines.spin.vertices();
    const auto weak=channel.weak();
    const auto v=validation_detail::import_expression(a,weak.loop);
    const auto b=p.tree.get(a);
    if (b!=validation_detail::import_expression(a,weak.born))
        throw std::logic_error("Weak and photonic transfer projections disagree");
    const S pi(a,a.atom("Pi"));
    const auto dressing=photon_detail::attach_moments(a,sew_pair_vertex(),p.second_moments,k.m,k.s);
    // Two charged lines require both open ends and the connected
    // photon products. A neutrino has only the opposite end.
    const auto photon=chiral?(k.final_charge*k.final_charge*dressing/(16*pi*pi)).get(a):
        validation_detail::import_expression(a,channel.photons().loop);
    const auto strong=f.color==3?expr(a.mul({dressing.get(a),validation_detail::import_expression(a,
        sew_open_line(sm,f.name,"Z",fermion_sector::qcd).loop_factor)})):zero;
    neutral_transfer_expression result{expr(b),expr(photon),expr(v),expr(a.add({v,photon})),strong};
    if (beam==field) {
        auto other=channel;
        other.swap_daughters=true;
        const auto w=other.weak();
        const auto g=other.photons();
        auto subtract=[&](Id direct,const amp_expression& exchanged) {
            return a.add({direct,a.mul({a.integer(-1),validation_detail::import_expression(a,exchanged)})});
        };
        const Id ew=subtract(v,w.loop);
        const Id em=subtract(photon,g.loop);
        return {expr(subtract(b,w.born)),expr(em),expr(ew),expr(a.add({ew,em})),zero};
    }
    if (has_exchange_pairing(sm,nu,f))
        return with_partner_transfer(sm,a,channel,lines,std::move(result));
    return result;
}
} // namespace hepcat::sm_loop
