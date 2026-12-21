#include "sm_pair_charged_transfer.hpp"
#include "sm_pair_ordered.hpp"

namespace hepcat::sm_loop {
using pair_detail::charged::S;
exchange_pair_expression pair_detail::charged_exchange(const model& sm,const std::string& b,
                                                        const std::string& f,std::array<int,4> h) {
    const auto& beam=sm.particle(b);
    const auto& field=sm.particle(f);
    if (beam.name!=b || field.name!=f || beam.spin2!=1 || field.spin2!=1 ||
        beam.color!=1 || field.color!=1 || beam.mass!="0" || field.mass=="0" ||
        !has_exchange_pairing(sm,beam,field))
        throw std::invalid_argument("Expected a neutral lepton and its charged partner");
    Algebra a(&sm.algebra());
    const S s(a,a.atom("LoopS")),z(a,a.atom("LoopCosTheta"));
    const auto k=weak_inputs(sm,b,f,a,s,[&](Id i){return S(a,i);},true);
    auto expr=[&](S v){return amp_expression(a,v.get(a),{"0","0",field.mass,field.mass});};
    if (h[0]!=-1 || h[1]!=1) {
        const auto zero=expr(S{});
        return {zero,zero,zero,zero,zero,zero};
    }
    const virtual_spin<S> state(k,z,h);
    // Interchange the two fermion rows and keep the columns fixed.
    // The exchanged upper row is the outgoing charged fermion.
    // The lower row is the incident antineutrino.
    auto crossed=state;
    std::swap(crossed.initial.left,crossed.final.left);
    std::swap(crossed.initial.row,crossed.final.row);
    crossed.L=state.p-state.Q;
    crossed.Q=state.p-state.L;
    // Rationalize the small term in both spacelike transfers.
    const S B=2*state.ki*state.kf,m2=k.m*k.m,small=-m2*m2/(s/2-m2+B);
    const S t=small-B*(1-z),u=small-B*(1+z);
    const charged::transfer p(sm,a,beam,field,beam,field,crossed,t,s,u,true);
    auto direct=pairing{sm,b,f,h,true}.neutral();
    auto read=[&](const amp_expression& x){return S(a,validation_detail::import_expression(a,x));};
    const auto born=p.tree(),loop=p.shifted()+p.vertex(true)+p.vertex(false)+p.boxes();
    auto total_born=expr(read(direct.born)+born),total_loop=expr(read(direct.loop)+loop);
    return {std::move(direct.born),expr(born),std::move(total_born),
            std::move(direct.loop),expr(loop),std::move(total_loop)};
}
} // namespace hepcat::sm_loop
