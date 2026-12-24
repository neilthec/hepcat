#include "sm_pair_exchange.hpp"
#include "sm_pair_charged_bridge.hpp"
#include "sm_pair_ordered.hpp"
#include "sm_pair_weak_inputs.hpp"
#include "loop_sewing.hpp"

namespace hepcat::sm_loop {
exchange_pair_expression sew_exchange_pair(const model& sm,const std::string& beam,
                                           const std::string& field,std::array<int,4> h) {
    for (int i:h) if (i!=1 && i!=-1)
        throw std::invalid_argument("Expected twice-helicities +1 or -1");
    const auto& incoming=sm.particle(beam);
    const auto& outgoing=sm.particle(field);
    if (incoming.mass!="0" && outgoing.mass=="0" &&
        incoming.color==1 && outgoing.color==1 && incoming.spin2==1 && outgoing.spin2==1 &&
        incoming.name==beam && outgoing.name==field) {
        // Reciprocity of the real, diagonal model. Exchange both
        // spinor rows and both columns before the spin sum. Rotating
        // the scattering plane back onto +z gives one helicity sign
        // per external leg. The causal moments retain their i0.
        const std::array<int,4> reversed{h[2],h[3],h[0],h[1]};
        const int phase=h[0]*h[1]*h[2]*h[3];
        Algebra a(&sm.algebra());
        auto expr=[&](Id id){return amp_expression(a,id,{incoming.mass,incoming.mass,"0","0"});};
        auto turn=[&](const amp_expression& x){
            return expr(a.mul({a.integer(phase),validation_detail::import_expression(a,x)}));
        };
        if (pair_detail::has_exchange_pairing(sm,incoming,outgoing)) {
            const auto p=pair_detail::charged_exchange(sm,field,beam,reversed);
            return {turn(p.direct_born),turn(p.exchange_born),turn(p.born),
                    turn(p.direct),turn(p.exchange),turn(p.loop)};
        }
        const auto p=sew_neutral_pair(sm,field,beam,reversed);
        const auto b=turn(p.born),v=turn(p.loop),zero=expr(a.integer(0));
        return {b,zero,b,v,zero,v};
    }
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
    // Cross the two rows before contracting. Substituting the crossed
    // scattering cosine 1+2s/t into the direct answer would obscure the
    // finite forward limit of this neutral exchange.
    const auto crossed=pair_detail::pairing{sm,beam,field,h,true,true}.weak();
    auto swap=[&](const amp_expression& x){
        return a.mul({a.integer(-1),validation_detail::import_expression(a,x)});
    };
    const auto bx=swap(crossed.born),vx=swap(crossed.loop);
    return {std::move(w.born),expr(bx),expr(a.add({b,bx})),
            std::move(w.loop),expr(vx),expr(a.add({v,vx}))};
}

exchange_pair_expression sew_neutrino_scattering(const model& sm,const std::string& beam,
                                                 const std::string& field,bool like) {
    const auto& f=sm.particle(beam);
    const auto& g=sm.particle(field);
    if (sm.is_feynman() || sm.has_sewing_flags() || f.name!=beam || g.name!=field ||
        f.spin2!=1 || f.color!=1 || f.mass!="0" || g.spin2!=1 || g.color!=1 || g.mass!="0" ||
        (beam==field && !like) || (beam!=field && pair_detail::has_exchange_pairing(sm,f,g)))
        throw std::invalid_argument("Expected neutral massless elastic currents without annihilation");
    // Start with the two chiral rows. Reverse the second current before
    // sewing for equal-sign beams. Fermi antisymmetry applies to the
    // amplitudes before taking the Born interference.
    pair_detail::pairing lines{sm,beam,field,{-1,1,-1,1},true,true,like};
    auto t=lines.weak();
    Algebra a(&sm.algebra());
    auto expr=[&](Id id){return amp_expression(a,id,{"0","0","0","0"});};
    if (beam!=field) {
        const auto zero=expr(a.integer(0));
        return {t.born,zero,t.born,t.loop,zero,t.loop};
    }
    lines.swap_daughters=true;
    const auto u=lines.weak();
    auto read=[&](const amp_expression& x){return validation_detail::import_expression(a,x);};
    const auto bu=a.mul({a.integer(-1),read(u.born)}),vu=a.mul({a.integer(-1),read(u.loop)});
    const auto b=a.add({read(t.born),bu}),v=a.add({read(t.loop),vu});
    return {std::move(t.born),expr(bu),expr(b),std::move(t.loop),expr(vu),expr(v)};
}
} // namespace hepcat::sm_loop
