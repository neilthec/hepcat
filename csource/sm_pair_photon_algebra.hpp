#pragma once
#include "sm_pair_spin.hpp"
#include "sm_symbolic_inputs.hpp"

namespace hepcat::sm_loop {
namespace pair_detail {
template<class C> C pair_photon_element(const dyad<C>& m,int i,int j) {
    return i?(j?m.d:m.c):(j?m.b:m.a);
}
}

namespace photon_detail {
// Exact scalar nodes let the numerical and symbolic projections use
// identical two-component sewing. Unattached integers are basis entries.
struct scalar {
    Algebra* arena=nullptr;
    Id node{};
    int literal=0;
    scalar(int value=0):literal(value) {}
    scalar(Algebra& a,Id id):arena(&a),node(id) {}
    Id get(Algebra& a) const {return arena?node:a.integer(literal);}
    friend bool operator==(scalar x,int n) {
        return x.arena?x.node==x.arena->integer(n):x.literal==n;
    }
    friend scalar operator+(scalar x,scalar y) {
        auto* a=x.arena?x.arena:y.arena;
        if(!a) return x.literal+y.literal;
        return {*a,a->add({x.get(*a),y.get(*a)})};
    }
    friend scalar operator*(scalar x,scalar y) {
        auto* a=x.arena?x.arena:y.arena;
        if(!a) return x.literal*y.literal;
        return {*a,a->mul({x.get(*a),y.get(*a)})};
    }
    friend scalar operator-(scalar x){return (-1)*x;}
    friend scalar operator-(scalar x,scalar y){return x+(-y);}
    friend scalar operator/(scalar x,scalar y) {
        if (!x.arena && !y.arena) throw std::logic_error("Missing algebra for symbolic fraction");
        auto& a=*(x.arena?x.arena:y.arena);
        return {a,a.mul({x.get(a),a.pow(y.get(a),-1)})};
    }
    friend scalar sqrt(scalar x) {
        auto& a=*x.arena;
        return {a,a.call("Power",{x.node,a.exact(mpq_class(1,2))})};
    }
    friend scalar sin(scalar x){return {*x.arena,x.arena->call("Sin",{x.node})};}
    friend scalar cos(scalar x){return {*x.arena,x.arena->call("Cos",{x.node})};}
};
struct cartesian {
    scalar re,im;
    cartesian(scalar a=0,scalar b=0):re(a),im(b) {}
    scalar real() const {return re;}
    scalar imag() const {return im;}
    friend cartesian operator+(cartesian v,cartesian w){return {v.re+w.re,v.im+w.im};}
    friend cartesian operator-(cartesian v){return {-v.re,-v.im};}
    friend cartesian operator-(cartesian v,cartesian w){return v+(-w);}
    friend cartesian operator*(cartesian v,cartesian w){
        return {v.re*w.re-v.im*w.im,v.re*w.im+v.im*w.re};
    }
};

} // namespace photon_detail
} // namespace hepcat::sm_loop
