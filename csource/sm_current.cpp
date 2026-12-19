#include "sm_current.hpp"
#include <array>
#include <cmath>
#include <stdexcept>
#include <utility>

namespace hepcat::sm_loop {
namespace {
using real=long double;

// The parity-even trace of an alternating product of two-component matrices
// reduces by P adj(Q) + Q adj(P) = 2 (P,Q). Contract a and b with the
// conserved currents. A closed metric trace weighs D in the regulator.
// Indices 0,1,2,3 label p,r,k,t. The two insertions 4,5 label a,b.
// Here (p+r)^2=(k+t)^2=1 and x=2(p,k).
using polynomial=std::array<std::array<real,3>,3>; // D^i x^j
using product=std::array<unsigned,8>;

void accumulate(const product& pairs,int sign,polynomial& out) {
    auto links=pairs;
    unsigned loops=0;
    for (unsigned i:{4u,5u}) {
        unsigned a=8,b=8;
        for (unsigned j=0;j<8;++j) if (links[j]==i) {
            if (a==8) a=j;
            else b=j;
        }
        if (b==8) throw std::logic_error("Missing contracted polarization");
        if ((a^1u)==b) {
            ++loops;
            links[a]=8;
        } else {
            links[a]=links[b^1u];
            links[b^1u]=8;
        }
        links[b]=8;
    }
    std::array<real,3> v{real(sign)/4,0,0};
    for (unsigned j=0;j<8;j+=2) {
        if (links[j]==8) continue;
        // Twice the dot product is 1, x or 1-x on the two-particle cut.
        switch (links[j]^links[j+1]) {
        case 0: return;
        case 1: break;
        case 2: v={0,v[0],v[1]}; break;
        case 3: v={v[0],v[1]-v[0],v[2]-v[1]}; break;
        default: throw std::logic_error("Invalid scalar product");
        }
    }
    for (unsigned j=0;j<3;++j) out[loops][j]+=v[j];
}

void contract(product order,unsigned pos,int sign,polynomial& out) {
    if (pos==8) return accumulate(order,sign,out);
    // Move each partner to the adjacent position. Every crossed
    // spinor insertion changes the sign of the remaining product.
    for (unsigned j=pos+1;j<8;++j) {
        auto term=order;
        for (unsigned k=j;k>pos+1;--k) std::swap(term[k],term[k-1]);
        contract(term,pos+2,sign,out);
        sign=-sign;
    }
}

current_terms vertex(real l,real pi2) {
    polynomial a{};
    contract({0,5,2,4,3,5,1,4},0,1,a);
    // Divide by the Born trace (2-D)/2. The polynomial division
    // must be exact separately for every power of x.
    std::array<real,3> constant{},epsilon{};
    for (unsigned j=0;j<3;++j) {
        if (a[0][j]+2*a[1][j]+4*a[2][j]!=0)
            throw std::logic_error("Nonfactorizing spin projection");
        constant[j]=a[0][j]-8*a[2][j];
        epsilon[j]=4*a[2][j];
    }
    // The exchange gives 1/x. With weight [x(1-x)]^(-eps),
    // <1/x>=2-1/eps and <x>=1/2. Include the remaining bubble
    // 1/(eps (1-2 eps)) and Re exp(eps (l+i pi)).
    const real pole=-constant[0];
    const real zero=2*constant[0]-epsilon[0]+constant[1]+constant[2]/2;
    const real one=2*epsilon[0]+epsilon[1]+epsilon[2]/2;
    const real single=zero+2*pole;
    return {pole,single+l*pole,one+2*single+l*single+(l*l-pi2)*pole/2};
}
} // namespace

current_terms massless_vertex(real log_ratio) {
    if (!std::isfinite(log_ratio)) throw std::invalid_argument("Invalid scale logarithm");
    const real pi=std::acos(-1.L);
    return vertex(log_ratio,pi*pi);
}

real subtracted_current(real x1,real x2) {
    if (!(x1>0 && x1<=1 && x2>0 && x2<=1 && x1+x2>=1))
        throw std::invalid_argument("Expected physical three-body energy fractions");
    return -(1-x1)/x2-(1-x2)/x1;
}

} // namespace hepcat::sm_loop
