#pragma once
#include "sm_pair_cycles.hpp"
#include "sm_pair_photon_algebra.hpp"
#include "sm_pair_virtual_spin.hpp"

namespace hepcat::sm_loop::pair_detail {

// The two chiral coefficients multiply the left and right spinor
// products. A mass identity gives the divergence at an oriented end.
// Terms proportional to the inverse of an adjacent link belong to
// products with fewer links, not the four-link projection below.
template<class T> struct chiral_end {
    T l,r;
    chiral_end divergence(T left,T right) const {
        return {left*r-right*l,left*l-right*r};
    }
};

template<class T> struct weak_link {
    bool scalar;
    T mass2;
    chiral_end<T> upper,lower,div_upper,div_lower;

    template<class Product> T join(Product product) const {
        using insert=typename external_line<T>::insertion;
        const dyad<T> unit{1,0,0,1};
        auto flip=[&](chiral_end<T> a,chiral_end<T> b) {
            return product(insert{unit,{a.l,a.r},true},insert{unit,{b.l,b.r},true});
        };
        if (scalar) return -flip(upper,lower);
        const auto dual=trace<T>([&](dyad<T> x,dyad<T> y) {
            return product(insert{x,{upper.l,upper.r},false},insert{y,{lower.l,lower.r},false});
        });
        // The momentum flows out of one end and into the other.
        return dual+flip(div_upper,div_lower)/mass2;
    }
};

template<class T> struct weak_cycle {
    bool crossed,charged;
    T upper_mass,lower_mass;
    std::array<weak_link<T>,2> links;

    template<class Sink>
    void sew(const virtual_spin<T>& spin,Sink add) const {
        spin.sew_product(crossed,upper_mass,lower_mass,[&](int i,auto product) {
            return links[i].join(product);
        },add);
    }
};

// Project only the massive links. Both orders with a photon already
// belong to sew_pair_virtual. No higher-point amplitude is consulted.
template<class T,class Convert>
std::vector<weak_cycle<T>> weak_cycles(const model& sm,const std::string& beam,
        const std::string& field,Algebra& a,const two_mass_parameters<T>& k,Convert get) {
    const auto& f=sm.particle(beam);
    const auto& g=sm.particle(field);
    symbolic::inputs ends(sm,a);
    std::vector<weak_cycle<T>> out;
    auto couplings=[&](const auto& from,const auto& to,const auto& boson) {
        auto p=ends.coupling(from,to,boson);
        return chiral_end<T>{get(p.first),get(p.second)};
    };
    pair_cycles(sm,f,g,[&](const auto& x,const auto& y,const auto& A,const auto& B,
                           const auto& lowerA,const auto& lowerB,bool crossed) {
        if (sm.particle(A).mass=="0" || sm.particle(B).mass=="0") return;
        const T u=get(ends.mass(x.name)),v=get(ends.mass(y.name));
        const bool changed=x.name!=f.name;
        if (changed!=(y.name!=g.name) || f.color!=x.color || g.color!=y.color)
            throw std::invalid_argument("Unsupported flavor or color routing in weak product");
        auto link=[&](const auto& hi,const auto& lo,bool second) {
            const auto& p=sm.particle(hi);
            if (p.color!=1 || (p.spin2!=2 && p.spin2!=0))
                throw std::invalid_argument("Expected colorless weak vector or scalar");
            const auto up=couplings(f,x,hi),down=couplings(g,y,lo);
            const T M=get(ends.mass(hi));
            // The right end of the upper line is the first insertion.
            // Reversing the lower line exchanges its two mass arguments.
            const auto h=second?up.divergence(k.beam_mass,u):up.divergence(u,k.beam_mass);
            const auto l=second!=crossed?down.divergence(k.m,v):down.divergence(v,k.m);
            return weak_link<T>{p.spin2==0,M*M,up,down,h,l};
        };
        out.push_back({crossed,changed,u,v,{link(A,lowerA,false),link(B,lowerB,true)}});
    });
    if (out.empty()) throw std::invalid_argument("No massive weak products");
    return out;
}
} // namespace hepcat::sm_loop::pair_detail
