#pragma once
#include "sm_boson_cycle.hpp"
#include "sm_gluon_coupling.hpp"

namespace hepcat::sm_loop::open_cycle {
// The oriented line runs from column to row. Along the other side
// of the cut the ordered insertions run from row to column.
struct gluon_order {
    std::vector<unsigned> on_quark,on_gluon;
    bool contact=false;

    // Acting on the two spinor indices along an adjoint link gives
    // (l+l').e u + 2[p(e.u) - e(p.u)]. Two adjacent insertions at
    // one corner have a local product for each of the two orders.
    template<class T,class Get>
    T transport(const model& sm,const symbolic::inputs& d,Get get,
                std::vector<boson_cycle::leg> legs,boson_cycle::block& block,bool reverse) {
        for (const auto& v:legs) if (sm.particle(v.field).color!=8)
            throw std::invalid_argument("Expected only octet ends on an adjoint link");
        const auto& u=legs.front();
        const auto& w=legs.back();
        if (reverse) std::swap(legs.at(1),legs.at(2));
        const auto& x=legs.at(1);
        const auto g=get(gluon_detail::strong_coupling(sm,d.a));
        on_gluon.push_back(x.slot);
        if (legs.size()==3) {
            auto pair=[&](unsigned a,unsigned b,unsigned c,dyad_moments::pencil p,int n) {
                boson_cycle::choice t;
                t.sign=n;
                t.product.pair(a,b);
                t.product.insert(c,p);
                block.choices.push_back(t);
            };
            using dyad_moments::operator-;
            pair(u.slot,w.slot,x.slot,u.momentum-w.momentum,1);
            pair(u.slot,x.slot,w.slot,x.momentum,2);
            pair(x.slot,w.slot,u.slot,x.momentum,-2);
            return g;
        }
        if (legs.size()!=4) throw std::invalid_argument("Unexpected number of adjoint ends");
        contact=true;
        const auto& y=legs[2];
        on_gluon.push_back(y.slot);
        block.paired(u,w,x,y,-1);
        block.paired(u,y,x,w,2);
        block.paired(u,x,y,w,-2);
        return g*g;
    }

    // T^c X T^c = tr(X)/2 - X/(2N). Each external action on the
    // adjoint piece appends a commutator to T^c. Resolve the result
    // in (T^a T^b, T^b T^a, delta^{ab} 1) or T^a for a single gluon.
    Id project(Algebra& a,int n,bool adjoint,unsigned component) const {
        const unsigned m=on_quark.size()+on_gluon.size();
        if (m>2 || component<1 || component>(m==2?3:1))
            throw std::invalid_argument("Invalid color component of the projected line");
        const auto index=[&]() {
            const auto slot=on_gluon.empty()?on_quark.back():on_gluon.front();
            return slot==8?1u:2u;
        };
        if (!adjoint) return a.integer(m!=2 || index()==component);
        if (n!=3) throw std::invalid_argument("Expected fundamental quark endpoints");
        if (!m) return a.exact(mpq_class(n*n-1,2*n));
        if (m==2) {
            if (component==3) return a.exact(mpq_class(on_gluon.size()==1?-1:1,4));
            if (on_gluon.size()==1 || index()!=component) return a.integer(0);
        }
        return a.exact(on_gluon.empty()?mpq_class(-1,2*n):mpq_class(n,2));
    }
};
} // namespace hepcat::sm_loop::open_cycle
