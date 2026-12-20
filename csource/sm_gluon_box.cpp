#include "sm_gluon_box.hpp"
#include "reduce.hpp"

#include <cmath>
#include <stdexcept>

namespace hepcat::sm_loop {
namespace {
using R=long double;
using C=std::complex<R>;
using dyad=std::array<Id,4>;

void check_helicity(int h) {
    if (h!=1 && h!=-1) throw std::invalid_argument("Expected a common gluon helicity +1 or -1");
}

// Keep the powers of det(L)=muPerp2 until integration. For a scalar
// N-gon with r=N-2 such factors the shifted integral has a simple UV pole.
// (-eps)_r Gamma(eps) -> -(r-1)!, times the simplex volume 1/(N-1)!.
// Here N=4 and the two scalar orientations count once each.
// Brandhuber et al., hep-th/0506068, Sec. 3.1.
constexpr long factorial(unsigned n) { return n<2?1:n*factorial(n-1); }
constexpr unsigned corners=4, orientations=2;
mpq_class integrated_factor(unsigned determinants) {
    if (!determinants || determinants+2!=corners)
        throw std::logic_error("Wrong degree for a logarithmic shifted box");
    mpq_class q(-long(orientations)*factorial(determinants-1),16*factorial(corners-1));
    q.canonicalize();
    return q;
}

// The two null shifts adjacent to L annihilate their own spinor.
// Therefore both insertions act with the same L. For positive helicity
// L epsilon |i] = c_i |i>, and similarly for j. For negative helicity
// transpose L and exchange the spinors. Contract the outputs antisymmetrically.
Id shared_determinant(Algebra& a,int h) {
    const dyad l{a.atom("L11"),a.atom("L12"),a.atom("L21"),a.atom("L22")};
    auto entry=[&](unsigned i,unsigned j){return l[h>0?2*i+j:i+2*j];};
    auto minor=[&](unsigned i,unsigned j) {
        return a.add({a.mul({entry(0,i),entry(1,j)}),
                      a.mul({a.integer(-1),entry(1,i),entry(0,j)})});
    };
    const Id det=a.add({a.mul({l[0],l[3]}),a.mul({a.integer(-1),l[1],l[2]})});
    // L^T epsilon L = epsilon det L. Only impose the cut after contraction.
    if (minor(0,0)!=a.integer(0) || minor(1,1)!=a.integer(0) ||
        minor(0,1)!=det || a.add({minor(1,0),det})!=a.integer(0))
        throw std::logic_error("Invalid antisymmetric two-spinor contraction");
    return a.atom("muPerp2");
}

Id bracket(Algebra& a,int i,int j,bool angle) {
    auto end=[&](int k) {
        return a.call("Spinor",{a.atom("\"Helicity\""),a.atom(angle?"\"Angle\"":"\"Square\""),
                                a.integer(k)});
    };
    return a.call("SpinorChain",{end(i),end(j)});
}

// The HEPCAT angle and square brackets raise opposite ends. Their raw
// determinants have opposite signs, giving a minus sign per projection.
template<class T,class Bracket,class Divide>
T projected_pair(int i,int j,int h,Bracket b,Divide divide) {
    return divide(b(i,j,h<0),b(i,j,h>0));
}

C prefactor(unsigned powers) {
    const R pi=std::acos(-1.L);
    const auto q=integrated_factor(powers);
    return C{0,R(q.get_num().get_si())/R(q.get_den().get_si())/(pi*pi)};
}

} // namespace

gluon_box_formula same_helicity_box(int h) {
    check_helicity(h);
    Algebra a;
    const Id mass=shared_determinant(a,h);
    const std::vector<std::string> masses(corners,"0");
    auto b=[&](int i,int j,bool angle){return bracket(a,i,j,angle);};
    auto divide=[&](Id top,Id bottom){return a.mul({a.integer(-1),top,a.pow(bottom,-1)});};
    auto expression=[&](Id id){return amp_expression(a,id,masses);};
    Id coefficient=a.integer(1),first=coefficient;
    unsigned powers=0;
    for (int i=1;i<int(corners);i+=2) {
        const Id pair=projected_pair<Id>(i,i+1,h,b,divide);
        ++powers;
        if (i==1) first=a.mul({mass,pair});
        coefficient=a.mul({coefficient,pair});
    }
    const Id cut=a.mul({coefficient,a.pow(mass,powers)});
    const Id integrated=a.mul({a.exact(integrated_factor(powers)),a.atom("I"),
                               a.pow(a.atom("Pi"),-2),coefficient});
    return {expression(first),expression(cut),expression(integrated)};
}

C same_helicity_box_amplitude(const std::array<box_spinors,4>& spinors,int h) {
    check_helicity(h);
    auto b=[&](int i,int j,bool angle) {
        const auto& x=angle?spinors[i].angle:spinors[i].square;
        const auto& y=angle?spinors[j].angle:spinors[j].square;
        const auto det=x[0]*y[1]-x[1]*y[0];
        return angle?-det:det;
    };
    auto divide=[](C top,C bottom) {
        if (bottom==C{}) throw std::domain_error("Collinear bracket in the chosen box chart");
        return -top/bottom;
    };
    C coefficient=1;
    unsigned powers=0;
    for (int i=0;i<int(corners);i+=2) {
        coefficient*=projected_pair<C>(i,i+1,h,b,divide);
        ++powers;
    }
    const C value=coefficient*prefactor(powers);
    if (!std::isfinite(value.real()) || !std::isfinite(value.imag()))
        throw std::domain_error("Nonfinite gluon box primitive");
    return value;
}

R same_helicity_box_squared(int h) {
    check_helicity(h);
    // Each projected bracket ratio has unit modulus on the real section.
    return std::norm(prefactor(corners/2));
}
} // namespace hepcat::sm_loop
