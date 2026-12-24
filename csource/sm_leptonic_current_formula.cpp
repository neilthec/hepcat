#include "sm_leptonic_current.hpp"
#include "sm_pair_charged_spin.hpp"

namespace hepcat::sm_loop {
using pair_detail::charged::S;
using pair_detail::charged::neutrino;

leptonic_current_expression sew_leptonic_current(const model& sm,const std::string& i,
                                               const std::string& j,std::array<int,4> h) {
    for (int x:h) if (x!=1 && x!=-1) throw std::invalid_argument("Expected twice-helicities +1 or -1");
    const auto& f1=sm.particle(i);
    const auto& f2=sm.particle(j);
    const bool conjugate=i==f1.antiname;
    if (conjugate!=(j==f2.antiname))
        throw std::invalid_argument("Both currents must transfer the same charge");
    const auto& n1=neutrino(sm,f1.name);
    const auto& n2=neutrino(sm,f2.name);
    if (n1.name==n2.name) throw std::invalid_argument("Leptons in the same doublet also require neutral exchange");
    Algebra a(&sm.algebra());
    auto expr=[&](S x){return amp_expression(a,x.get(a),{"0",f1.mass,"0",f2.mass});};
    const int sign=conjugate?1:-1;
    if (h[0]!=sign || h[2]!=sign) return {expr(S{}),expr(S{})};
    symbolic::inputs d(sm,a);
    const S s(a,a.atom("LoopS")),z(a,a.atom("LoopCosTheta"));
    const S m1(a,d.mass(f1.name)),m2(a,d.mass(f2.name));
    two_mass_parameters<S> k{};
    k.s=s;
    // Each spinor line starts with the particle. In the negative current
    // both charged leptons come first, leaving the scattering angle
    // unchanged. Return helicities and masses in neutrino-first order.
    if (conjugate) {
        std::swap(h[0],h[1]);
        std::swap(h[2],h[3]);
    }
    const auto state=conjugate?pair_detail::charged::prepare(k,z,0,m2,0,h,m1)
                              :pair_detail::charged::prepare(k,z,m1,0,m2,h);
    const S B=2*state.ki*state.kf,t=-B*(1-z),u=m1*m1*m2*m2/s-B*(1+z);
    const pair_detail::charged::transfer x(sm,a,conjugate?f1:n1,conjugate?n1:f1,
                                           conjugate?f2:n2,conjugate?n2:f2,state,s,t,u,false);
    return {expr(x.tree()),expr(x.shifted()+x.vertex(true)+x.vertex(false)+x.boxes())};
}
} // namespace hepcat::sm_loop
