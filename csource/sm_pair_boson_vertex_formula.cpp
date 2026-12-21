#include "sm_pair_ordered.hpp"
#include "sm_pair_boson_vertex.hpp"
#include "sm_pair_weak_inputs.hpp"
#include "sm_pair_boson_vertex_kernel.hpp"

namespace hepcat::sm_loop {
boson_vertex_expression sew_pair_boson_vertices(const model& sm,const std::string& beam,
                                               const std::string& field,std::array<int,4> h) {
    return pair_detail::pairing{sm,beam,field,h}.boson_vertices();
}

boson_vertex_expression pair_detail::pairing::boson_vertices() const {
    const auto& h=helicity;
    for (int sign:h) if (sign!=1 && sign!=-1)
        throw std::invalid_argument("Expected twice-helicities +1 or -1");
    using S=photon_detail::scalar;
    Algebra a(&sm.algebra());
    auto get=[&](Id id){return S(a,id);};
    const auto s=get(a.atom("LoopS")),pi=get(a.atom("Pi"));
    const auto k=pair_detail::weak_inputs(sm,beam,field,a,s,get,isolate);
    const pair_detail::virtual_spin<S> spin(k,get(a.atom("LoopCosTheta")),h);
    using set=std::array<S,3>;
    set incident{},outgoing{},charged{},neutral{};
    for (const auto& path:pair_detail::boson_paths<S>(sm,beam,field,a,get)) {
        auto& line=path.incident?incident:outgoing;
        auto& sector=path.charged?charged:neutral;
        const auto local=path.sew(spin,[&](bool dual,unsigned mask,int i,int j,S value) {
            auto integral=path.integral(s,mask,[&](std::vector<S> inv,std::vector<S> m) {
                if (m.size()==1) return a.call("LoopTadpole",{m.front().get(a)});
                std::vector<Id> args{a.integer(i),a.integer(j)};
                for (auto x:inv) args.push_back(x.get(a));
                for (auto x:m) args.push_back(x.get(a));
                return a.call(m.size()==2?"LoopPairB":"LoopPairC",args);
            });
            auto term=value*get(integral);
            line[dual]=line[dual]+term;
            sector[dual]=sector[dual]+term;
        });
        line[2]=line[2]+local;
        sector[2]=sector[2]+local;
    }
    const auto& n=sm.particle(beam).mass;
    const auto& m=sm.particle(field).mass;
    auto expr=[&](S x){return amp_expression(a,x.get(a),{n,n,m,m});};
    auto pieces=[&](const set& t) {
        const auto factor=1/(16*pi*pi);
        return boson_vertex_pieces<amp_expression>{expr(t[1]*factor),expr(t[0]*factor),
            expr(t[2]*factor),expr((t[0]+t[2])*factor)};
    };
    set all;
    for (unsigned i=0;i<all.size();++i) all[i]=incident[i]+outgoing[i];
    return {expr(spin.vertices().tree),pieces(incident),pieces(outgoing),
            pieces(neutral),pieces(charged),pieces(all)};
}
} // namespace hepcat::sm_loop
