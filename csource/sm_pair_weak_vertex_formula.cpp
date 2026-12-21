#include "sm_pair_ordered.hpp"
#include "sm_pair_weak_vertex.hpp"
#include "sm_pair_weak_inputs.hpp"
#include "sm_pair_weak_vertex_kernel.hpp"

namespace hepcat::sm_loop {
weak_vertex_expression sew_pair_weak_vertices(const model& sm,const std::string& beam,
                                              const std::string& field,std::array<int,4> h) {
    return pair_detail::pairing{sm,beam,field,h}.fermion_vertices();
}

weak_vertex_expression pair_detail::pairing::fermion_vertices() const {
    const auto& h=helicity;
    for (int sign:h) if (sign!=1 && sign!=-1)
        throw std::invalid_argument("Expected twice-helicities +1 or -1");
    using S=photon_detail::scalar;
    Algebra a(&sm.algebra());
    auto get=[&](Id id){return S(a,id);};
    const auto s=get(a.atom("LoopS")),pi=get(a.atom("Pi"));
    const auto k=pair_detail::weak_inputs(sm,beam,field,a,s,get,isolate);
    const pair_detail::virtual_spin<S> spin(k,get(a.atom("LoopCosTheta")),h);
    using set=std::array<S,5>;
    set incident{},outgoing{},charged{},neutral{};
    for (const auto& c:pair_detail::vertex_paths<S>(sm,beam,field,a,get)) {
        const Id u=(c.mass*c.mass).get(a),e=(c.external*c.external).get(a),w=c.boson2.get(a);
        auto& line=c.incident?incident:outgoing;
        auto& sector=c.charged?charged:neutral;
        const auto local=c.sew(spin,[&](unsigned mask,int i,int j,S value) {
            if (value==0) return;
            const auto x=a.integer(i),y=a.integer(j);
            const auto integral=mask==3?a.call("LoopTadpole",{w}):
                mask?a.call("LoopPairB",{x,y,e,w,u}):a.call("LoopPairC",{x,y,e,s.get(a),e,w,u,u});
            const auto term=value*get(integral);
            line[mask]=line[mask]+term;
            sector[mask]=sector[mask]+term;
        });
        line[4]=line[4]+local;
        sector[4]=sector[4]+local;
    }
    const auto& n=sm.particle(beam).mass;
    const auto& m=sm.particle(field).mass;
    auto expr=[&](S x){return amp_expression(a,x.get(a),{n,n,m,m});};
    auto pieces=[&](const set& t) {
        const auto factor=1/(16*pi*pi);
        const auto total=t[0]+t[1]+t[2]+t[3];
        return weak_vertex_pieces<amp_expression>{
            expr(t[0]*factor),expr(t[1]*factor),expr(t[2]*factor),expr(t[3]*factor),
            expr(total*factor),expr(t[4]*factor),expr((total+t[4])*factor)};
    };
    set all;
    for (unsigned i=0;i<all.size();++i) all[i]=incident[i]+outgoing[i];
    return {expr(spin.vertices().tree),pieces(incident),pieces(outgoing),
            pieces(neutral),pieces(charged),pieces(all)};
}
} // namespace hepcat::sm_loop
