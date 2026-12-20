#include "sm_pair_weak_box.hpp"
#include "sm_pair_weak_kernel.hpp"

namespace hepcat::sm_loop {
weak_box_expression sew_pair_weak_boxes(const model& sm,const std::string& beam,
                                        const std::string& field,std::array<int,4> h) {
    for (int sign:h) if (sign!=1 && sign!=-1)
        throw std::invalid_argument("Expected twice-helicities +1 or -1");
    using S=photon_detail::scalar;
    Algebra a(&sm.algebra());
    auto get=[&](Id id){return S(a,id);};
    const auto s=get(a.atom("LoopS")),pi=get(a.atom("Pi"));
    const auto k=photon_detail::inputs(sm,beam,field,a,s,get);
    const pair_detail::virtual_spin<S> spin(k,get(a.atom("LoopCosTheta")),h);
    const S n2=k.beam_mass*k.beam_mass,m2=k.m*k.m;
    S neutral,charged;
    for (const auto& c:pair_detail::weak_cycles(sm,beam,field,a,k,get)) {
        const auto t=spin.transfer(c.crossed);
        const S u=c.upper_mass*c.upper_mass,v=c.lower_mass*c.lower_mass;
        auto& sum=c.charged?charged:neutral;
        c.sew(spin,[&](int i,int j,S w) {
            if (w==0) return;
            const auto d=a.call("LoopPairD",{a.integer(i),a.integer(j),
                n2.get(a),n2.get(a),m2.get(a),m2.get(a),s.get(a),t.get(a),
                c.links[0].mass2.get(a),u.get(a),c.links[1].mass2.get(a),v.get(a)});
            sum=sum+w*get(d);
        });
    }
    neutral=neutral/(16*pi*pi);
    charged=charged/(16*pi*pi);
    const auto& n=sm.particle(beam).mass;
    const auto& m=sm.particle(field).mass;
    auto expr=[&](S x){return amp_expression(a,x.get(a),{n,n,m,m});};
    return {expr(spin.vertices().tree),expr(neutral),expr(charged),expr(neutral+charged)};
}
} // namespace hepcat::sm_loop
