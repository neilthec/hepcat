#include "sm_semileptonic_current.hpp"
#include "sm_semileptonic_inputs.hpp"
#include "sm_pair_charged_spin.hpp"

namespace hepcat::sm_loop {
semileptonic_current_expression sew_semileptonic_current(const model& sm,const std::string& beam,
                                                       const std::string& field,std::array<int,4> h) {
    using pair_detail::charged::S;
    for (int x:h) if (x!=1 && x!=-1) throw std::invalid_argument("Expected twice-helicities +1 or -1");
    const bool inverse=sm.particle(beam).color==3;
    const auto& lepton=inverse?field:beam;
    const auto& up=inverse?beam:field;
    const auto& f1=sm.particle(lepton);
    const auto& n1=pair_detail::charged::neutrino(sm,f1.name);
    const auto& n2=sm.particle(up);
    const auto& f2=pair_detail::charged::down_partner(sm,n2);
    const bool conjugate=lepton==f1.antiname;
    if (conjugate!=(up==n2.antiname))
        throw std::invalid_argument("Lepton and quark labels must request the same charge");
    Algebra a(&sm.algebra());
    // For real diagonal couplings CP reverses all helicities. Rotating
    // the beam back to +z supplies one helicity sign per external spinor.
    // The absorptive parts of the loop integrals keep the same i0.
    const int sign=conjugate?h[0]*h[1]*h[2]*h[3]:1;
    if (conjugate) for (auto& x:h) x=-x;
    const std::vector<std::string> masses=inverse?
        std::vector<std::string>{n2.mass,f2.mass,"0",f1.mass}:
        std::vector<std::string>{"0",f1.mass,n2.mass,f2.mass};
    auto expr=[&](S x){return amp_expression(a,(sign*x).get(a),masses);};
    if (h[inverse?2:0]!=-1) return {expr(S{}),expr(S{}),expr(S{}),expr(S{})};
    symbolic::inputs d(sm,a);
    const S s(a,a.atom("LoopS")),z(a,a.atom("LoopCosTheta"));
    const S m1(a,d.mass(f1.name)),n(a,d.mass(n2.name)),m2(a,d.mass(f2.name));
    two_mass_parameters<S> k{};
    k.s=s;
    const auto state=inverse?pair_detail::charged::prepare(k,z,m2,0,m1,h,n)
                            :pair_detail::charged::prepare(k,z,m1,n,m2,h);
    // Evaluate t and u from their small endpoint values. This avoids
    // subtracting two large nearly equal quantities near either beam.
    const S B=2*state.ki*state.kf,r=state.root;
    const S q=inverse?state.ki:state.kf;
    const S c=(s+n*n-m2*m2)/(2*r)+q,e=(s-n*n+m2*m2)/(2*r)+q;
    const S t=n*n*(m1*m1/r-m2*m2/e)/c-B*(1-z);
    const S u=m2*m2*(m1*m1/r-n*n/c)/e-B*(1+z);
    // Interchanging the two pairs preserves s, t and u. Each vertex
    // and box must still be sewn with the actual open line at each end.
    const pair_detail::charged::transfer x(sm,a,inverse?n2:n1,inverse?f2:f1,
                                           inverse?n1:n2,inverse?f1:f2,state,s,t,u,false);
    const auto ew=x.shifted()+x.vertex(true)+x.vertex(false)+x.boxes();
    const auto qcd=x.gluon(inverse);
    return {expr(x.tree()),expr(ew),expr(qcd),expr(ew+qcd)};
}
} // namespace hepcat::sm_loop
