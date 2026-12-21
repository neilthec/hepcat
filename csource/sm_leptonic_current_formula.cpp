#include "sm_leptonic_current.hpp"
#include "sm_pair_charged_transfer.hpp"

namespace hepcat::sm_loop {
namespace {
using pair_detail::charged::S;
using pair_detail::charged::spin;

const model_particle& neutrino(const model& sm,const std::string& name) {
    const auto& field=sm.particle(name);
    if (name!=field.name || field.spin2!=1 || field.mass=="0" || field.color!=1)
        throw std::invalid_argument("Expected a charged lepton");
    const model_particle* partner=nullptr;
    for (const auto& n:sm.particles())
        if (n.spin2==1 && n.mass=="0" && n.color==1 && pair_detail::has_exchange_pairing(sm,n,field)) {
            if (partner) throw std::invalid_argument("Ambiguous lepton current");
            partner=&n;
        }
    if (!partner) throw std::invalid_argument("No neutral partner found");
    return *partner;
}

// A massless neutrino and a massive antilepton have different energies.
// In their rest frame E_charged+|p| = sqrt(s), exactly. Retain the
// small antilepton component m/s^(1/4), including for the electron.
spin prepare(const two_mass_parameters<S>& k,S z,S m1,S m2,std::array<int,4> h) {
    using std::sqrt;
    spin state(k,z,h);
    const S r=state.root;
    const S c=sqrt((1+z)/2),d=sqrt((1-z)/2);
    const S ki=(k.s-m1*m1)/(2*r),kf=(k.s-m2*m2)/(2*r);
    state.p={2*ki,0,0,0};
    const S x=2*kf*c*d;
    state.Q={kf*(1+z),x,x,kf*(1-z)};
    state.P=state.Q-state.L;
    const S t=sqrt(r);
    using pair=std::array<S,2>;
    auto anti=[&](int spin,S m){return spin>0?pair{t,-m/t}:pair{m/t,-t};};
    state.initial={m1,anti(h[1],m1),{sqrt(2*ki),0},h[1]>0?pair{1,0}:pair{0,1},{0,1}};
    state.final={m2,{sqrt(2*kf),0},anti(h[3],m2),{-d,c},h[3]>0?pair{c,d}:pair{-d,c}};
    state.ki=ki;
    state.kf=kf;
    return state;
}
} // namespace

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
    const auto state=prepare(k,z,m1,m2,h);
    const S B=2*state.ki*state.kf,t=-B*(1-z),u=m1*m1*m2*m2/s-B*(1+z);
    const pair_detail::charged::transfer x(sm,a,n1,f1,n2,f2,state,s,t,u,false);
    return {expr(x.tree()),expr(x.shifted()+x.vertex(true)+x.vertex(false)+x.boxes())};
}
} // namespace hepcat::sm_loop
