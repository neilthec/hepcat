#pragma once
#include "sm_pair_spin.hpp"
#include "sm_two_mass_photon_kernel.hpp"
#include "sm_symbolic_inputs.hpp"

namespace hepcat::sm_loop {
namespace pair_detail {
template<class C> C pair_photon_element(const dyad<C>& m,int i,int j) {
    return i?(j?m.d:m.c):(j?m.b:m.a);
}
}

namespace photon_detail {
// Obtain masses, charge signs, chiral coefficients and Higgs couplings
// directly from the elementary ends. No higher entries are required.
template<class T,class Convert>
two_mass_parameters<T> inputs(const model& sm,const std::string& beam,
                               const std::string& field,Algebra& a,T s,Convert get,bool isolate=false) {
    const auto& f=sm.particle(beam);
    const auto& g=sm.particle(field);
    // Color-ordered kernels may also carry two open triplet lines.
    // Their caller supplies the coherent color projection. Public
    // single-current photon and weak APIs still require a singlet beam.
    const bool colored=isolate && f.color==3 && g.color==3;
    if (!(f.name==beam && field==g.name && (beam!=field || isolate) && f.spin2==1 && g.spin2==1 &&
          (f.color==1 || colored) && f.mass!="0" && g.mass!="0"))
        throw std::invalid_argument("Expected a massive lepton beam and distinct massive charged pair");
    symbolic::inputs ends(sm,a);
    const auto b=ends.coupling(f,f,"Z"),v=ends.coupling(g,g,"Z");
    const auto u=ends.coupling(f,f,"A.+"),w=ends.coupling(g,g,"A.+");
    const auto h=ends.coupling(f,f,"h"),y=ends.coupling(g,g,"h");
    if (u.first!=u.second || w.first!=w.second || h.first!=h.second || y.first!=y.second)
        throw std::invalid_argument("Expected a vector electric coupling and scalar Higgs coupling");
    const T z=get(ends.mass("Z")),mh=get(ends.mass("h"));
    const T weight=get(a.exact(mpq_class(std::abs(g.color),4)));
    return {{s,get(ends.mass(field)),z*z,get(u.first),get(w.first),get(b.first),get(b.second),
             get(v.first),get(v.second),weight},
            get(ends.mass(beam)),mh*mh,get(h.first),get(y.first)};
}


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
