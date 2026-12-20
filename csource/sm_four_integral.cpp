#include "sm_four_integral.hpp"
#include "loop_integral.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>
#include <vector>

namespace hepcat::sm_loop {
namespace {
using R=long double;
using C=std::complex<R>;
const R pi=std::acos(-1.L);

// log(x)/(x-1), here given h=x-1. Near zero retain the
// removable value even when 1+h would round to exactly 1.
C relative_log(C h) {
    C power=1,sum=1;
    for (int j=1;j<=16;++j) {
        power*=-h;
        sum+=power/R(j+1);
    }
    return sum;
}

// Fix the two parameters on the massive diagonal to 1-x and x.
// With m=(1-x)u+xv, Q=m-s*x*(1-x), integrate out y to leave
// dz/[(m+(b-t)z)*(Q+(m+b)z+b*z*z)] on the positive half-line.
// The two cuts come from the separate logarithms of b-t and Q.
C rational(R m,R Q,R b,R t) {
    const R c=b-t;
    if (b==0) {
        const R r=m*m, h=c*Q/r-1;
        if (std::abs(h)<.125L) return relative_log(h)/r;
        return C(-std::log(std::abs(c*Q/r)),Q<0 || c<0?pi:0)/(r-c*Q);
    }
    // Factor the quadratic as b(z+z1)(z+z2) and take a divided
    // difference of the integral with two linear denominators.
    const R d=std::fma(-4*b,Q,(m+b)*(m+b));
    const C root=std::sqrt(C(d));
    const C z2=(m+b+root)/(2*b),z1=Q/(b*z2);
    if (c==0) {
        // At the second threshold the z integral reduces to
        // (1/m) times the integral of the quadratic alone.
        const R r=std::abs(root);
        if (r==0) return 2/(m*(m+b));
        if (d<0) return 2*std::atan(r/(m+b))/(m*r);
        if (r<.75L*(m+b)) return 2*std::atanh(r/(m+b))/(m*r);
        return std::log((m+b+r)*(m+b+r)/(4*b*Q))/(m*r);
    }
    auto J=[&](C z)->C {
        const C h=c*z/m-1.L;
        if (std::abs(h)<.125L) return relative_log(h)/m;
        const C L(std::log(std::abs(c)/m),c<0?-pi:0);
        const C logz=z.imag()==0?C(std::log(std::abs(z.real())),z.real()<0?-pi:0):std::log(z);
        return (L+logz)/(c*z-m);
    };
    if (std::abs(root)>.001L*(m+b))
        return (J(z1)-J(z2))/root;

    // When z1 and z2 coalesce, expand at their common midpoint z.
    // If also c*z=m, expand the log by its removable Taylor series.
    const R z=(m+b)/(2*b),h=c*z/m-1;
    const C e=root/(m+b);
    if (std::abs(h)<.125L) {
        const C a=h-e*(1+h),f=h+e*(1+h);
        C power=1,diff=1,sum=.5L;
        for (int i=2;i<=16;++i) {
            power*=-a;
            diff=power-f*diff;
            sum+=diff/R(i+1);
        }
        return c*sum/(m*m*b);
    }
    // log[(1+e)/(1-e)]/(2e) = 1 + e^2/3 + e^4/5 + ...
    const auto g=1.L+e*e*(1.L/3+e*e/5.L);
    return (c*(J(z1)+J(z2))/2.L-g/z)/(b*(c*z-m));
}

struct interval {
    R u,v,s,t,b;
    R center=0,width2=0,left=0,right=0;
    bool minimum=false,roots=false;
    std::vector<R> edges{0,1};
    interval(R u,R v,R s,R t,R b):u(u),v(v),s(s),t(t),b(b) {
        auto split=[&](R x){if (x>0 && x<1) edges.push_back(x);};
        const R span=std::abs(s)+v;
        split(u/span);
        split(1-v/span);
        minimum=s>v-u; // u <= v
        if (minimum) {
            const R d=(s-v)+u;
            center=d/(2*s);
            const R p=4*s*u;
            const R disc=std::fma(d,d,-p)-std::fma(4*s,u,-p);
            if (disc>=0) {
                roots=true;
                right=(d+std::sqrt(disc))/(2*s);
                left=disc==0?right:u/(s*right);
                split(left);
                split(right);
            } else {
                width2=-disc/(4*s*s);
                split(center);
                split(center-std::sqrt(width2));
                split(center+std::sqrt(width2));
            }
        }
        std::sort(edges.begin(),edges.end());
        edges.erase(std::unique(edges.begin(),edges.end()),edges.end());
    }

    C at(R start,R step) const {
        // Keep each distance from a root to sub-ulp precision.
        const R x=start+step,y=(1-start)-step;
        const R m=u+(v-u)*x;
        const R dx=(start-center)+step;
        const R q=roots?s*((start-left)+step)*((start-right)+step):
                  minimum?s*(dx*dx+width2):u+x*((v-u)-s*y);
        return rational(m,q,b,t);
    }

    C integrate(const std::vector<std::pair<R,R>>& rule) const {
        C sum{},loss{};
        for (std::size_t j=1;j<edges.size();++j) {
            const R lo=edges[j-1],hi=edges[j],half=(hi-lo)/2;
            for (auto [z,w]:rule) {
                const R z3=z*z*z,h=half*z3*z3;
                const auto term=(6*w*h/z)*(at(lo,h)+at(hi,-h));
                const auto next=sum+(term-loss);
                loss=(next-sum)-(term-loss);
                sum=next;
            }
        }
        return sum;
    }
};

// Real part of Li2(x+i0). Transform to [0,1/2] before summing.
R real_dilog(R x) {
    if (x==1) return pi*pi/6;
    if (x>.5L) return pi*pi/6-std::log(x)*std::log(std::abs(1-x))-real_dilog(1-x);
    if (x< -1) {
        const R l=std::log(-x);
        return -pi*pi/6-l*l/2-real_dilog(1/x);
    }
    if (x<0) {
        const R l=std::log1p(-x);
        return -real_dilog(x/(x-1))-l*l/2;
    }
    R term=x,sum=x;
    for (int n=2;n<=80;++n) {
        term*=x;
        const R next=sum+term/(n*n);
        if (sum==next) break;
        sum=next;
    }
    return sum;
}

C dilog(R x) {
    return {real_dilog(x),x>1?pi*std::log(x):0};
}
} // namespace

C finite_massless_box(R s,R t,R u,R v,R b) {
    for (auto z:{s,t,u,v,b})
        if (!std::isfinite(z)) throw std::invalid_argument("Nonfinite box input");
    if (u<=0 || v<=0 || b<0) throw std::invalid_argument("Expected positive diagonal masses and nonnegative b");
    if (s>0 && t>0) throw std::invalid_argument("Expected at most one timelike diagonal");
    if (t==0 && b==0) throw std::domain_error("Singular box at the massless link");
    if (u>v) std::swap(u,v);
    const auto scale=std::scalbn(1.L,std::ilogb(std::max({std::abs(s),std::abs(t),v,b})));
    const interval piece(u/scale,v/scale,s/scale,t/scale,b/scale);
    using loop_sewing::integral::unit_rule;
    static const std::array rules{unit_rule(24),unit_rule(48),unit_rule(96),
                                  unit_rule(192),unit_rule(384)};
    C prev{};
    for (const auto& rule:rules) {
        C value=piece.integrate(rule);
        if (t<=b && (!piece.roots || piece.left==piece.right)) value.imag(0);
        if (rule.size()>24 && std::isfinite(std::abs(value)) &&
            std::abs(value-prev)<=2.e-13L*std::abs(value)) return value/scale/scale;
        prev=value;
    }
    throw std::runtime_error("Finite box integral did not converge");
}
C finite_massless_box(R s,R t,R u,R v) {
    return finite_massless_box(s,t,u,v,0);
}

std::array<C,3> soft_massless_box(R s,R t,R v,R mu) {
    for (auto z:{s,t,v,mu})
        if (!std::isfinite(z)) throw std::invalid_argument("Nonfinite soft box input");
    if (v<0 || mu<=0) throw std::invalid_argument("Expected nonnegative box mass and positive scale");
    if (s>0 && t>0) throw std::invalid_argument("Expected at most one timelike diagonal");
    if (s==v || t==0) throw std::domain_error("Singular soft box kinematics");

    // s and t carry +i0. The double pole multiplies the full
    // normalization through epsilon^2 before removing the prefactor.
    const C logt(2*std::log(mu)-std::log(std::abs(t)),t>0?pi:0);
    if (v==0) {
        // Fully massless, Ellis and Zanderighi, Eq. (4.18).
        const C logs(2*std::log(mu)-std::log(std::abs(s)),s>0?pi:0);
        const R d=1/s/t;
        return {4*d,2*d*(logs+logt),d*(2.L*logs*logt-pi*pi)};
    }
    const C logs(std::log(std::abs((v-s)/v)),s>v?-pi:0);
    const C L=logt-2.L*logs;
    const R d=1/(s-v)/t;
    return {d,d*L,d*(L*L/2.L+4.L*dilog(s/v)+dilog(1+t/v)-pi*pi/6)};
}

} // namespace hepcat::sm_loop
