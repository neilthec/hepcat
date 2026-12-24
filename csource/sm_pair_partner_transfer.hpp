#pragma once
#include "sm_pair_charged_transfer.hpp"
#include "sm_pair_ordered_spin.hpp"

namespace hepcat::sm_loop::pair_detail {

// The external states are already ordered as two elastic fermion lines.
// Exchanging the rows makes each open line a transition within one
// doublet. The minus sign of this exchange belongs to charged::transfer.
template<class Project>
auto project_partner_transfer(const pairing& channel,Algebra& a,const ordered_spin& lines,
                              Project project) {
    const auto& sm=channel.sm;
    const auto& nu=sm.particle(channel.beam);
    const auto& f=sm.particle(channel.field);
    if (!channel.exchange_rows || !channel.isolate || nu.name==f.name ||
        nu.color!=f.color || !has_exchange_pairing(sm,nu,f))
        throw std::invalid_argument("Expected elastic scattering within one doublet");
    const auto& state=lines.spin;
    auto joined=state;
    std::swap(joined.initial.left,joined.final.left);
    std::swap(joined.initial.row,joined.final.row);
    joined.L=state.p-state.Q;
    joined.Q=state.p-state.L;

    // The charged link has invariant s for unlike fermion numbers
    // and u for like fermion numbers. The other two chords have the
    // original neutral transfer t and the remaining invariant u or s.
    const charged::transfer current(sm,a,nu,f,nu,f,joined,state.transfer(true),
                                    lines.k.s,state.transfer(false),true);
    return project(current);
}

inline neutral_transfer_expression with_partner_transfer(
        const model& sm,Algebra& a,const pairing& channel,const ordered_spin& lines,
        neutral_transfer_expression direct) {
    const auto& nu=sm.particle(channel.beam);
    const auto& f=sm.particle(channel.field);
    if (!channel.exchange_rows || !channel.isolate || nu.mass!="0" ||
        f.mass=="0" || nu.color!=1 || f.color!=1 || !has_exchange_pairing(sm,nu,f))
        throw std::invalid_argument("Expected elastic scattering within one lepton doublet");
    const auto [born,loop]=project_partner_transfer(channel,a,lines,[](const auto& current) {
        return std::pair{current.tree(),
            current.shifted()+current.vertex(true)+current.vertex(false)+current.boxes()};
    });
    auto add=[&](const amp_expression& part,const charged::S& delta) {
        const auto id=validation_detail::import_expression(a,part);
        return amp_expression(a,a.add({id,delta.get(a)}),{"0",f.mass,"0",f.mass});
    };
    // The neutral open-line photon correction stays separate. The
    // charged pairing includes its own photon attachments as a whole.
    direct.born=add(direct.born,born);
    direct.weak=add(direct.weak,loop);
    direct.loop=add(direct.loop,loop);
    return direct;
}
} // namespace hepcat::sm_loop::pair_detail
