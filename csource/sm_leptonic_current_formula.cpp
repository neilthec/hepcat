#include "sm_leptonic_current.hpp"
#include "sm_pair_charged_spin.hpp"

namespace hepcat::sm_loop {
using pair_detail::charged::S;
using pair_detail::charged::neutrino;

leptonic_current_expression sew_leptonic_current(const model& sm,const std::string& i,
                                               const std::string& j,std::array<int,4> h) {
    for (int x:h) if (x!=1 && x!=-1) throw std::invalid_argument("Expected twice-helicities +1 or -1");
    const auto& n1=neutrino(sm,i);
    const auto& n2=neutrino(sm,j);
    if (n1.name==n2.name) throw std::invalid_argument("Leptons in the same doublet also require neutral exchange");
    const auto& f1=sm.particle(i);
    const auto& f2=sm.particle(j);
    Algebra a(&sm.algebra());
    auto expr=[&](S x){return amp_expression(a,x.get(a),{"0",f1.mass,"0",f2.mass});};
    if (h[0]!=-1 || h[2]!=-1) return {expr(S{}),expr(S{})};
    symbolic::inputs d(sm,a);
    const S s(a,a.atom("LoopS")),z(a,a.atom("LoopCosTheta"));
    const S m1(a,d.mass(i)),m2(a,d.mass(j));
    two_mass_parameters<S> k{};
    k.s=s;
    const auto state=pair_detail::charged::prepare(k,z,m1,0,m2,h);
    const S B=2*state.ki*state.kf,t=-B*(1-z),u=m1*m1*m2*m2/s-B*(1+z);
    const pair_detail::charged::transfer x(sm,a,n1,f1,n2,f2,state,s,t,u,false);
    return {expr(x.tree()),expr(x.shifted()+x.vertex(true)+x.vertex(false)+x.boxes())};
}
} // namespace hepcat::sm_loop
