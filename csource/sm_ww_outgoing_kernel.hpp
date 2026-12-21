#pragma once
#include "sm_ww_outgoing.hpp"
#include "sm_ww_current_kernel.hpp"
#include "sm_boson_cycle.hpp"

namespace hepcat::sm_loop::ww_detail {
using namespace dyad_moments;
enum class outgoing_group { photon,weak,mixed,pair,single };
template<class V>
auto outgoing_groups() {
    using t=ww_outgoing_terms<V>;
    return std::array{&t::photon,&t::weak,&t::mixed,&t::pair,&t::single};
}

template<class T> struct final_cycle {
    outgoing_group group;
    int neutral;
    boson_cycle::path<T> path;
};
template<class T,class Get>
auto outgoing_paths(const model& sm,Algebra& a,Get get) {
    symbolic::inputs d(sm,a);
    loop_sewing::planner plan(sm);
    loop_sewing::options opt;
    opt.proper_only=true;
    std::vector<final_cycle<T>> out;
    for (std::string src:{"A.+","Z","h"}) {
        const auto Q=basis(1),R=basis(2);
        const std::vector<boson_cycle::leg> external{
            {src,10,Q+R},{"W+",8,(-1)*Q},{"W-",9,(-1)*R}};
        plan.for_each_cycle({src,"W+","W-"},[&](const loop_sewing::cycle& c) {
            if (c.closed_fermion) return true;
            unsigned charged=0;
            bool light=false;
            for (const auto& corner:c.corners) {
                const auto& f=sm.particle(corner.next);
                if (f.name=="W+") ++charged;
                light|=f.mass=="0";
            }
            using G=outgoing_group;
            const auto& v=c.corners;
            const auto group=v.size()==2?(v.front().leaves==1?G::pair:G::single):
                             light?G::photon:charged==2?G::weak:G::mixed;
            out.push_back({group,src=="h"?2:src=="Z"?1:0,{sm,d,get,plan,c,external}});
            return true;
        },opt);
    }
    return out;
}

// Reduce all loop products to coefficients of the external spinor
// products once per energy. A change of scattering angle or spin does
// not require another tensor integral.
template<class T,class V> struct outgoing_factors {
    using matrix=dyad<T>;
    using monomial=std::tuple<unsigned,int,bool,word>;
    std::map<monomial,V> terms;

    template<class Integral>
    outgoing_factors(const std::vector<final_cycle<T>>& paths,T s,T w,T norm,Integral integral) {
        auto invariant=[&](pencil x) {
            const int a=x[1],b=x[2];
            return a*b*s+((a-b)*(a-b))*w;
        };
        for (const auto& f:paths) {
            const auto& path=f.path;
            const auto& r=path.shifts;
            std::vector<T> inv{invariant(r[0])};
            if (r.size()==2) {
                inv.push_back(invariant(r[1]-r[0]));
                inv.push_back(invariant(r[1]));
            }
            for (const auto& part:path.pieces) for (bool dual:{false,true}) {
                if (dual && !part.dual) continue;
                for (const auto& [a,weight]:part.terms) {
                    word ext;
                    T factor=norm*part.coefficient*int(weight);
                    for (auto [i,j]:a.external) {
                        if (j<=2) factor=factor*(i==j?w:(s-2*w)/2);
                        else if ((i==1 && j==8) || (i==2 && j==9)) {factor=0;break;}
                        else ext.emplace_back(i,j);
                    }
                    if (factor==0) continue;
                    auto& slot=terms[{unsigned(f.group),f.neutral,dual,ext}];
                    slot=slot+factor*integral(inv,path.masses,path.rank,a.index,dual,a.dimension);
                }
            }
        }
    }

    void fill(ww_outgoing_terms<V>& o,const point<T>& p) const {
        const auto groups=outgoing_groups<V>();
        for (const auto& [key,value]:terms) {
            const int neutral=std::get<1>(key);
            const bool dual=std::get<2>(key);
            const auto& ext=std::get<3>(key);
            auto dyad_at=[&](label i)->matrix {
                if (i==1) return p.Q;
                if (i==2) return p.R;
                if (i==8) return p.X;
                if (i==9) return p.Y;
                if (i==10 && neutral==0) return p.photon_link();
                if (i==10 && neutral==1) return dual?p.dual_z:p.Z;
                throw std::logic_error("Unsupported external dyad");
            };
            T factor=neutral==2?p.scalar:T(1);
            for (auto [i,j]:ext) factor=factor*p.dot(dyad_at(i),dyad_at(j));
            auto& part=o.*groups[std::get<0>(key)];
            auto& x=dual?part.projected:part.full;
            x=x+factor*value;
        }
        for (auto member:groups) o.loop=o.loop+(o.*member).full;
    }
};
} // namespace hepcat::sm_loop::ww_detail
