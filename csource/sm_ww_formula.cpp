#include "sm_ww_kernel.hpp"

namespace hepcat::sm_loop {
closed_ww_expression sew_ww_closed(const model& sm,const std::string& beam,ww_spins h) {
    using S=photon_detail::scalar;
    Algebra a(&sm.algebra());
    auto get=[&](Id id){return S(a,id);};
    const auto s=get(a.atom("LoopS")),z=get(a.atom("LoopCosTheta"));
    const auto k=ww_detail::inputs<S>(sm,beam,a,get);
    const ww_detail::point<S> p(k,s,z,h);
    const auto shifts=ww_detail::symbolic_shifts(a,sm,k,p);
    const S factor=(get(a.atom("D"))-2)/2;
    const Id w=(k.mw*k.mw).get(a);
    S loops{};
    for (const auto& f:k.paths) {
        const Id m=(f.m*f.m).get(a),n=(f.n*f.n).get(a);
        auto moment=[&](int i,int j,int l=0) {
            std::vector<Id> v{a.integer(i),a.integer(j)};
            if (l) v.push_back(a.integer(l));
            v.insert(v.end(),{w,w,s.get(a),m,n,m});
            return get(a.call("LoopPairC",v));
        };
        ww_detail::moments<S> c{};
        c.zero=moment(0,0);
        c.metric=factor*moment(-1,-1);
        for (int i=0;i<2;++i) {
            c.one[i]=moment(i+1,0);
            c.metric_one[i]=factor*moment(-1,-1,i+1);
            for (int j=0;j<2;++j) c.two[i][j]=moment(1+std::min(i,j),1+std::max(i,j));
        }
        for (int i=0;i<4;++i) c.three[i]=moment(1+(i>=3),1+(i>=2),1+(i>=1));
        loops=loops+ww_detail::join(p,f,c);
    }
    auto expr=[&](S x) {
        const auto& n=sm.particle(beam).mass;
        const auto& m=sm.particle("W+").mass;
        return amp_expression(a,x.get(a),{n,n,m,m});
    };
    return {expr(p.born),expr(shifts),expr(loops),expr(shifts+loops)};
}
} // namespace hepcat::sm_loop
