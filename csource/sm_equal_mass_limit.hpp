#pragma once
#include "loop_integral.hpp"
#include <algorithm>
#include <cmath>
#include <complex>
#include <optional>
#include <stdexcept>
#include <vector>

namespace hepcat::sm_loop::equal_mass_detail {
using real=long double;
using complex=std::complex<real>;

// Integral of 1/[(1-x)a+xb-x(1-x)p-i0] for a,b positive.
// Keep the timelike imaginary part and the removable pseudothreshold.
inline complex edge(real p,real a,real b) {
    const real h=a+b-p;
    const real d=std::fma(h,h,-4*a*b);
    if (d<0) {
        const real r=std::sqrt(-d);
        return 2*std::atan2(r,h)/r;
    }
    if (d==0) {
        if (h<=0) throw std::domain_error("Two-mass threshold in scalar edge integral");
        return 2/h;
    }
    const real r=std::sqrt(d);
    const real v=r/std::abs(h);
    const real log=v<.75L ? 2*std::atanh(v) :
        2*std::log((std::abs(h)+r)/2)-std::log(a)-std::log(b);
    return complex(std::copysign(log,h), h<0?2*std::acos(-1.L):0)/r;
}

// Two almost coincident chords with equal mass and identical distances
// to their neighbours. Combine their parameters as X z and X (1-z).
// At fixed z the new squared mass is b=a-t z(1-z), the adjacent
// invariant h'=h-t z(1-z). This identity retains the actual transfer t.
// Integrate X/Delta in the triangle and X/Delta^2 in the box. The
// latter is the derivative of C0 with respect to b (holding h' fixed).
// Integration by parts in the remaining triangle gives the two edges.
// Use this chart only away from its own threshold and determinant zeros.
inline std::optional<complex> coincident_chords(const std::vector<real>& s,real a) {
    if (a<=0 || (s.size()!=3 && s.size()!=6)) return {};
    const bool box=s.size()==6;
    real h=s[0],t=s[2],r=0;
    if (box) {
        if (s[1]!=h || s[2]!=h || s[3]!=h) return {};
        t=s[4]; r=s[5];
        if (std::abs(t)>std::abs(r)) std::swap(t,r);
    } else if (s[1]!=h) {
        if (s[2]==s[1]) { t=h; h=s[1]; }
        else if (s[2]==h) t=s[1];
        else return {};
    }
    if (std::abs(t)>.02L*a || h<=std::abs(t) ||
        std::abs(4*a-h)<=std::abs(t)) return {};
    const real c=2*a-h, p=4*a-r;
    const real det=a*p-c*c;
    if (box && std::abs(det)<=std::max(2*std::abs(p*t),1.e-6L*(std::abs(a*p)+c*c))) return {};
    // It is p*K, rather than K alone, that occurs here. Its two
    // boundary values both tend to zero as r approaches 4a.
    const complex diagonal=box && p!=0 ? edge(r,a,a) : complex{};
    static const auto rule=loop_sewing::integral::unit_rule(12);
    complex total{};
    for (const auto& [z,w]:rule) {
        const real d=t*z*(1-z), b=a-d;
        const auto K=edge(h-d,a,b);
        if (box) total+=w*(p*diagonal-2*c*K)/(2*(det-d*p));
        else total-=w*(std::log1p(-d/a)+h*K)/(2*(h-d));
    }
    return total;
}
} // namespace hepcat::sm_loop::equal_mass_detail
