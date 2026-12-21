#pragma once
#include "sm_pair_cycles.hpp"
#include "sm_pair_photon_algebra.hpp"
#include "sm_pair_virtual_spin.hpp"

namespace hepcat::sm_loop::pair_detail {

// Two fermion pairs have two open ends and handle photons separately.
// A general neutral source may instead supply just one corrected end.
enum class vertex_scope { both_weak, incoming_electroweak };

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

    template<class Product> T parts(Product product) const {
        using insert=typename external_line<T>::insertion;
        const dyad<T> unit{1,0,0,1};
        auto flip=[&](chiral_end<T> a,chiral_end<T> b,bool longitudinal) {
            return product(insert{unit,{a.l,a.r},true},insert{unit,{b.l,b.r},true},longitudinal);
        };
        if (scalar) return -flip(upper,lower,false);
        const auto dual=trace<T>([&](dyad<T> x,dyad<T> y) {
            return product(insert{x,{upper.l,upper.r},false},insert{y,{lower.l,lower.r},false},false);
        });
        // The momentum flows out of one end and into the other.
        if (mass2==0) return dual;
        return dual+flip(div_upper,div_lower,true)/mass2;
    }
    template<class Product> T join(Product product) const {
        return parts([&](const auto& a,const auto& b,bool){return product(a,b);});
    }
};

template<class T> struct weak_cycle {
    bool crossed,charged;
    T upper_mass,lower_mass;
    std::array<weak_link<T>,2> links;

    using matrix=dyad<T>;
    using line=external_line<T>;
    using insertion=typename line::insertion;

    // Coefficient of det(r)-m^2 on ONE line. Contract the left end first.
    // If both ends are longitudinal the left remainder still sees the
    // original right momentum. Only the projected left insertion can
    // enter the right remainder. This keeps the common term exactly once.
    static T remainder(const line& f,matrix right,matrix r,T unit,
                       const insertion& a,const insertion& b,
                       bool left_q,bool right_q,chiral_end<T> left,chiral_end<T> last) {
        T value{};
        if (left_q) {
            const auto x=right_q?insertion{r-unit*right,{last.l,last.r},false}
                                :insertion{unit*b.x,{b.g[0],b.g[1]},b.flips};
            for (int i:{0,1})
                value=value-(i?left.r:left.l)*x.g[i]*f.sandwich(i,i^x.flips,x.at(i));
        }
        if (right_q) for (int i:{0,1}) {
            const int o=i^a.flips;
            value=value+unit*a.g[i]*(o?last.r:last.l)*f.sandwich(i,o,a.at(i));
        }
        return value;
    }

    // The two bits select a projected factor or its remainder on each
    // line. The latter cancels the corresponding denominator exactly.
    T coefficient(const virtual_spin<T>& spin,unsigned removed,T a,matrix x,T b,matrix y) const {
        const auto r=a*spin.p-x, R=crossed?b*spin.Q-y:b*spin.P+y;
        return links[0].parts([&](const insertion& A,const insertion& B,bool q) {
            return links[1].parts([&](const insertion& C,const insertion& D,bool t) {
                if (removed && !q && !t) return T{};
                const T high=removed&1?
                    remainder(spin.initial,spin.p,r,a,C,A,t,q,links[1].upper,links[0].upper):
                    spin.initial.join(C,A,r,a,upper_mass);
                if (high==0) return T{};
                const auto& left=crossed?B:D;
                const auto& right=crossed?D:B;
                const T low=removed&2?
                    remainder(spin.final,spin.P,R,b,left,right,crossed?q:t,crossed?t:q,
                              links[!crossed].lower,links[crossed].lower):
                    spin.final.join(left,right,R,b,lower_mass);
                return high*low;
            });
        });
    }

    // One order for the tensor coefficients and the exported moments.
    template<class F>
    auto integral(const virtual_spin<T>& spin,unsigned removed,F f) const {
        const auto& k=spin.k;
        const T s=k.s,a=k.beam_mass*k.beam_mass,b=k.m*k.m;
        const T A=links[0].mass2,B=links[1].mass2,u=upper_mass*upper_mass,v=lower_mass*lower_mass;
        switch (removed) {
        case 0: return f({a,a,b,b,s,spin.transfer(crossed)},{A,u,B,v});
        case 1: return f({s,b,b},{A,B,v});
        case 2: return f({a,a,s},{A,u,B});
        case 3: return f({s},{A,B});
        default: throw std::logic_error("Invalid fermion denominator mask");
        }
    }

    template<class Sink>
    void restore(const virtual_spin<T>& spin,unsigned removed,Sink add) const {
        if (links[0].scalar && links[1].scalar) return;
        spin.moments(crossed,removed,[&](T a,matrix x,T b,matrix y) {
            return coefficient(spin,removed,a,x,b,y);
        },add);
    }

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
        const std::string& field,Algebra& a,const two_mass_parameters<T>& k,Convert get,
        bool isolate=false) {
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
    },isolate?pair_order::direct:pair_order::unique);
    if (out.empty()) throw std::invalid_argument("No massive weak products");
    return out;
}
} // namespace hepcat::sm_loop::pair_detail
