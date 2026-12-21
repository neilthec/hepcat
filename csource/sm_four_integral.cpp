#include "sm_four_integral.hpp"
#include "sm_triangle.hpp"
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
        if (span==0) return;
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

C null_triangle_metric(R s,R u,R v,R b,R mu) {
    if (!(mu>0 && u>=0 && v>=0 && b>=0) || !std::isfinite(s+u+v+b+mu))
        throw std::invalid_argument("Invalid metric triangle");
    if (!s && !u && !v && !b)
        throw std::domain_error("Scaleless metric triangle");
    // Half the simplex integral of log(mu^2/Delta), with the cut on
    // the lower rim. Integrate the linear parameter exactly. Factored
    // distances keep both logarithms finite near a cut endpoint.
    if (v>b) std::swap(v,b);
    const interval line(v,b,s,0,0);
    static const auto rule=loop_sewing::integral::unit_rule(64);
    C sum{};
    for (unsigned j=1;j<line.edges.size();++j) {
        const R lo=line.edges[j-1],hi=line.edges[j],half=(hi-lo)/2;
        for (auto [z,w]:rule) for (int sign:{1,-1}) {
            const R z2=z*z,step=sign*half*z2*z2,start=sign>0?lo:hi;
            const R x=start+step,y=(1-start)-step;
            const R a=u*y+b*x;
            const R delta=(start-line.center)+step;
            const R q=line.roots?s*((start-line.left)+step)*((start-line.right)+step):
                line.minimum?s*(delta*delta+line.width2):v*y+b*x-s*x*y;
            // Integral of log along the segment from a to q. Use the
            // divided difference of x log x, including coincident ends.
            C average;
            if (a>0 && std::abs(q-a)<.1L*a)
                average=std::log(a)-1.L+(q/a)*relative_log((q-a)/a);
            else if (q==0 && a>0) average=std::log(a)-1.L;
            else {
                const C logarithm(std::log(std::abs(q)),q<0?-pi:0);
                average=a==0?logarithm-1.L:(q*logarithm-a*std::log(a))/(q-a)-1.L;
            }
            sum+=2*w*std::abs(step)*y/z*(2*std::log(mu)-average);
        }
    }
    return sum;
}

namespace {
// Integrate (a0+a1 h)/(A+B h+C h^2)^2 from zero to one. The substitution
// h=t/(1+t) and a scaling leave 1+2kt+t^2. Its zeroth and second
// squared-denominator moments agree by t -> 1/t. Near k=1 the integral
// and its derivative follow from the convergent beta integral series.
C partition(C A,C B,C E,C a0,C a1) {
    const C root=std::sqrt(A)*std::sqrt(E);
    const C k=(2.L*A+B)/(2.L*root), delta=k-1.L;
    C j0,j1;
    if (std::abs(delta)<.1L) {
        j0=1.L/3; j1=1.L/6;
        C w=1;
        for (int n=1;n<=14;++n) {
            w*=-delta*R(n+1)/R(2*n+1);
            j1+=w*R(n+1)/R(2*(2*n+3));
            j0+=w*R(n+2)/R(2*(2*n+3));
        }
    } else {
        const C r=std::sqrt(k-1.L)*std::sqrt(k+1.L);
        const C J=std::log(k+r)/r;
        j0=(k-J)/(2.L*(k*k-1.L));
        j1=(k*J-1.L)/(2.L*(k*k-1.L));
    }
    return (j0*(a0/A+(a0+a1)/E)+j1*(2.L*a0+a1)/root)/root;
}

// The four parameters are X=r(1-x), Y=(1-r)(1-h), Z=r x, W=(1-r)h.
// Integrate h exactly and put y=(1-r)/r on a ray that avoids the
// physical cut. A positive s rotates y down, a positive d rotates it
// up. The integration is regular when s+d=0, without Gram division.
C mixed_finite(const interval& curve,const std::vector<std::pair<R,R>>& rule) {
    const auto s=curve.s,d=curve.t,b=curve.b;
    const C phase=curve.roots?C(.5L,-std::sqrt(.75L)):d>b?C(.5L,std::sqrt(.75L)):C(1);
    C sum{};
    for (unsigned j=1;j<curve.edges.size();++j) {
        const R lo=curve.edges[j-1],hi=curve.edges[j],half=(hi-lo)/2;
        for (auto [z,w]:rule) for (int sign:{1,-1}) {
            const R z2=z*z,step=sign*half*z2*z2*z2,start=sign>0?lo:hi;
            const R x=start+step,f=(1-start)-step,m=curve.u*f+curve.v*x;
            const R dx=(start-curve.center)+step;
            const R q=curve.roots?s*((start-curve.left)+step)*((start-curve.right)+step):
                curve.minimum?s*(dx*dx+curve.width2):m-s*x*f;
            const R linear=m+b,quadratic=std::abs(d)+b;
            const R y0=std::min(std::abs(q)/linear,std::sqrt(std::abs(q)/quadratic));
            const R y1=std::max(y0,linear/quadratic);
            const R y2=d>b && b?m*b/((d-b)*(d-b)):0;
            C integral{};
            auto segment=[&](R a,R end,bool tail=false) {
                for (auto [l,weight]:rule) {
                    const R t=tail?a/(l*l*l):a+(end-a)*l;
                    const C y=phase*t,r=1.L/(1.L+y);
                    const C a0=curve.u==0?x*r*(curve.v-2*s-s*r*f):r*(m+d-s*r*x*f);
                    const C a1=b*y*r;
                    const C den=q+y*m;
                    integral+=phase*y*weight*(tail?3*t/l:end-a)*
                        partition(den,y*(b+(b-d)*y),den+b*y*(1.L+y),a0,a1);
                }
            };
            R last=0;
            for (const R bound:{std::min(y0,1.L),std::max(y0,1.L),y1,y2}) {
                if (bound<=last) continue;
                if (!last) {segment(0,bound);last=bound;continue;}
                while (last<bound) {
                    const R next=std::min(4*last,bound);
                    segment(last,next);
                    last=next;
                }
            }
            segment(last,0,true);
            sum+=6*w*std::abs(step)/z*integral;
        }
    }
    return sum;
}
} // namespace

std::array<C,3> null_mixed_box(R s,R d,R u,R v,R b,R mu) {
    if (!(u>=0 && v>=0 && b>=0 && mu>0) || !std::isfinite(s+d+u+v+b+mu) ||
        (s>0 && d>0) || (d==0 && b==0))
        throw std::invalid_argument("Invalid mixed box kinematics");
    if (u>v) std::swap(u,v);
    if (!u && !v) {
        const C ld(2*std::log(mu)-std::log(std::abs(d)),d>0?pi:0);
        if (b || s==0) throw std::domain_error("Unsupported massless box boundary");
        // H is the scalar six-dimensional box. Use the log divided
        // difference and its derivative on the common analytic sheet.
        const R h=-(s+d)/d;
        C H,slope;
        if (std::abs(h)<.1L) {
            R J=0,Jp=0;
            for (int n=20;n>=0;--n) {Jp=-J-h*Jp;J=1.L/(1+n)-h*J;}
            const C half(-std::log1p(h)/2,s>0?pi:-pi);
            H=-J*half/d;
            slope=(-(1+h)*Jp*half+J/2)/d;
        } else {
            const C l(std::log(std::abs(d/s)),(int(s>0)-int(d>0))*pi);
            H=-(l*l+pi*pi)/(2*(s+d));
            slope=(l-s*H)/(s+d);
        }
        return {2.L/s,2.L*ld/s,(ld*ld+2*d*H)/s-slope};
    }
    if (!u && b) throw std::domain_error("A massive fermion needs two massive links");
    std::array<C,3> result{};
    if (!u) {
        // Integrate the parameter derivatives X-Y and X-W first.
        // d times each first moment equals s times the Z moment
        // plus a difference of faces. Only the Z remainder is finite.
        result=soft_massless_box(s,d,v,mu);
        for (auto& entry:result) entry*=d;
        const C L(s<v/2?std::log1p(-s/v):std::log(std::abs((v-s)/v)),s>v?-pi:0);
        const C divided=s==0?-1.L/v:L/s;
        result[1]+=2.L*divided;
        result[2]+=2.L*(finite_triangle(0,d,0,v,0,0)-
                        (s==0?1.L/v:dilog(s/v)/s)-divided*(L-std::log(mu*mu/v)));
    }
    const interval curve(u,v,s,d,b);
    using loop_sewing::integral::unit_rule;
    static const std::array rules{unit_rule(18),unit_rule(30),unit_rule(44),unit_rule(70),unit_rule(110)};
    C prev{};
    for (const auto& rule:rules) {
        const C value=mixed_finite(curve,rule);
        if (rule.size()>18 && std::isfinite(std::abs(value)) &&
            std::abs(value-prev)<1.e-11L*(std::abs(value)+1/std::max({v,b,std::abs(d),std::abs(s)}))) {
            result[2]+=value;
            return result;
        }
        prev=value;
    }
    throw std::runtime_error("Mixed box did not converge at s="+std::to_string(s)+", d="+std::to_string(d)+", u="+std::to_string(u)+", v="+std::to_string(v)+", b="+std::to_string(b));
}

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
