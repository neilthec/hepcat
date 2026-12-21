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

// Preserve coincident shells such as v=0 and w=s. A single rounded
// product inside an FMA can displace a threshold into the interval.
R difference(R a,R b,R c,R d) {
    const R cd=c*d;
    return std::fma(a,b,-cd)-std::fma(c,d,-cd);
}

// A quadrature point is stored relative to one end of its interval.
// This preserves distances much smaller than an ulp of a root.
struct point {
    R end,delta;
    R from(R root=0) const { return (end-root)+delta; }
};

// The two endpoint quadratics and the discriminant can all change
// sign in the simplex. Factor their real roots before integration.
struct quadratic {
    R a,b,c,r=0,t=0;
    bool factored=false;
    quadratic(R a,R b,R c):a(a),b(b),c(c) {}
    quadratic reverse() const { return {c,b,a}; }

    void split(std::vector<R>& edges) {
        auto edge=[&](R x) {
            if (x>0 && x<1) edges.push_back(x);
            // A branch point just outside the interval still controls
            // the variation at its nearest endpoint.
            if (x<0 && x>-.05L) {
                edges.push_back(-x);
                if (x>-1.e-6L) edges.push_back(std::sqrt(-x));
            }
            if (x>1 && x<1.05L) {
                edges.push_back(2-x);
                if (x<1+1.e-6L) edges.push_back(1-std::sqrt(x-1));
            }
        };
        if (a==0) {
            if (b!=0) { r=-c/b; edge(r); factored=true; }
            return;
        }
        const R disc=difference(b,b,4*a,c);
        if (disc<0) {
            const R center=-b/(2*a),width=std::sqrt(-disc)/(2*std::abs(a));
            edge(center);
            if (width<.05L) { edge(center-width); edge(center+width); }
            return;
        }
        const R q=-(b+std::copysign(std::sqrt(disc),b))/2;
        r=q/a; t=q?c/q:0;
        edge(r); edge(t);
        factored=true;
    }

    R operator()(point x) const {
        if (!factored) return std::fma(std::fma(a,x.from(),b),x.from(),c);
        if (!a) return b*x.from(r);
        return a*x.from(r)*x.from(t);
    }
};

// Set the parameter ratios to (z, X, 1-X). For z>1 integrate in
// t=1/z instead, rescaling the ratios to (1, t X, t(1-X)).
// The inner polynomial at X=0 and X=1 has values c and e. With
// h=1 or t it is c*(1-X)+e*X-s*h^2*X*(1-X). Its discriminant
// is h^2*d. The remaining measure is h/(1+t) in either chart.
struct chart {
    quadratic start,finish,disc;
    R s;
    bool inverse;
    std::vector<R> edges{0,1};
    chart(quadratic a,quadratic b,quadratic d,R s,bool inv)
        : start(inv?a.reverse():a),finish(inv?b.reverse():b),
          disc(inv?d.reverse():d),s(s),inverse(inv) {
        start.split(edges); finish.split(edges); disc.split(edges);
        std::sort(edges.begin(),edges.end());
        edges.erase(std::unique(edges.begin(),edges.end()),edges.end());
    }

    C operator()(point x) const {
        const R h=inverse?x.from():1;
        const R c=start(x),e=finish(x),d=disc(x);
        const R m=std::fma(-s,h*h,c+e);
        if (d<0) {
            const R root=std::sqrt(-d),sign=s<0?-1:1;
            return 2*sign*std::atan2(h*root,sign*m)/root;
        }
        if (!d) {
            if (m==0 || (m<0)!=(c<0))
                throw std::domain_error("Pinched scalar triangle");
            return 2*h/m;
        }
        const R root=std::sqrt(d),k=h*root,u=std::abs(m);
        // Principal value log|(m+k)/(m-k)|. When k and |m| nearly
        // coincide, use m^2-k^2=4*c*e to keep the endpoint logarithm.
        const R scale=std::max(k,u);
        const R ratio=std::min(k,u)/scale;
        const R log=ratio<.75L?2*std::atanh(ratio):
            2*std::log((k+u)/2)-std::log(std::abs(c))-std::log(std::abs(e));
        // One positive imaginary contribution per zero of the
        // polynomial strictly inside (0,1), before the C0 minus sign.
        const int zeros=(c<0)!=(e<0)?1:(m<0)!=(c<0)?2:0;
        return C(std::copysign(log,m),pi*zeros)/root;
    }

    // Keep the simplex parameters on the scalar integral. In the inner
    // coordinate r=hX its polynomial is c+k*r+s*r^2. No division by
    // the determinant of the two external momenta is involved.
    std::array<C,3> weighted(point x,R k) const {
        const R h=inverse?x.from():1;
        const R c=start(x),e=finish(x),d=disc(x);
        if (h*(std::abs(k)+std::abs(s)*h)<.35L*std::abs(c)) {
            // In this smooth corner the endpoint-log formulas lose
            // digits in the first and second moments.
            static const auto nodes=loop_sewing::integral::unit_rule(14);
            std::array<C,3> out{};
            for (const auto& [t,w]:nodes) {
                const R r=t*h,value=h*w/std::fma(r,std::fma(s,r,k),c);
                out[0]+=value; out[1]+=r*value; out[2]+=r*r*value;
            }
            return out;
        }
        const auto zeroth=(*this)(x);
        if (d>=0) {
            // When the second root is remote, (r-root)/Delta is
            // smooth even on the cut. Integrate the remaining linear
            // denominator with log1p, also covering s=0 exactly.
            const R b=(k+std::copysign(std::sqrt(d),k))/2;
            if (std::abs(s*h)<.5L*std::abs(b)) {
                const R root=-c/b,z=h*s/b;
                R first,second;
                if (std::abs(z)<.01L) {
                    R a=0,beta=0;
                    for (int n=10;n>=0;--n) {
                        a=1.L/(n+1)-z*a;
                        beta=1.L/(n+2)-z*beta;
                    }
                    first=h*a/b;
                    second=h*h*beta/b;
                } else {
                    first=std::log1p(z)/s;
                    second=(h-b*first)/s;
                }
                const C one=root*zeroth+first;
                return {zeroth,one,root*one+second};
            }
        }
        if (s==0) throw std::domain_error("Degenerate triangle polynomial");
        const C logarithm(std::log(std::abs(e))-std::log(std::abs(c)),
                          pi*((c<0)-(e<0)));
        const C one=(logarithm-k*zeroth)/(2*s);
        return {zeroth,one,(h-c*zeroth-k*one)/s};
    }

    triangle_moments moments(const std::vector<std::pair<R,R>>& rule,
                             R b,R l,std::array<int,3> label) const {
        triangle_moments sum{},loss{};
        for (std::size_t j=1;j<edges.size();++j) {
            const R lo=edges[j-1],hi=edges[j],half=(hi-lo)/2;
            for (auto [z,weight]:rule) {
                const R y=z*z*z,delta=half*y*y;
                for (point x:{point{lo,delta},point{hi,-delta}}) {
                    const R t=x.from(),h=inverse?t:1;
                    const auto values=weighted(x,inverse?std::fma(b,t,l):std::fma(l,t,b));
                    const auto a0=values[0],a1=values[1],a2=values[2];
                    // In the original order each weight is affine
                    // in r with a common denominator 1+t.
                    const R offset[]={inverse?1:t,0,h},slope[]={0,1,-1};
                    const R den=1+t;
                    const int i=label[1],k=label[2];
                    auto one=[&](int u) {return (offset[u]*a0+slope[u]*a1)/den;};
                    auto two=[&](int u,int v) {
                        return (offset[u]*offset[v]*a0+
                            (offset[u]*slope[v]+offset[v]*slope[u])*a1+
                            slope[u]*slope[v]*a2)/(den*den);
                    };
                    const triangle_moments term{a0,one(i),one(k),two(i,i),two(i,k),two(k,k)};
                    for (unsigned r=0;r<sum.size();++r) {
                        const C value=term[r]*(6*weight*delta/(z*den))-loss[r];
                        const auto next=sum[r]+value;
                        loss[r]=(next-sum[r])-value;
                        sum[r]=next;
                    }
                }
            }
        }
        return sum;
    }

    C integrate(const std::vector<std::pair<R,R>>& rule) const {
        C sum{},loss{};
        for (std::size_t j=1;j<edges.size();++j) {
            const R lo=edges[j-1],hi=edges[j],half=(hi-lo)/2;
            for (auto [z,weight]:rule) {
                // A sixth power smooths both inverse square roots and logs.
                const R y=z*z*z,delta=half*y*y;
                const point left{lo,delta},right{hi,-delta};
                const auto term=(6*weight*delta/z)*((*this)(left)/(1+left.from())
                                                   +(*this)(right)/(1+right.from()));
                const auto next=sum+(term-loss);
                loss=(next-sum)-(term-loss);
                sum=next;
            }
        }
        return sum;
    }
};

// Equal external invariants and internal masses. In barycentric polar
// coordinates the denominator is a-s/3+s*r^2/2-i0. Integrate radially
// to the nearest edge, r=1/(sqrt(6)*cos(theta)), in six equal sectors.
C symmetric_triangle(R s,R a) {
    using loop_sewing::integral::unit_rule;
    static const auto rule=unit_rule(48);
    const R d=std::fma(3.L,a,-s);
    if (d==0 || s==3*a) throw std::domain_error("Leading singularity of symmetric scalar triangle");
    const R end=pi/3;
    C integral{};
    if (s>=4*a) {
        // The radial logarithm has an integrable zero at theta=c.
        // Integrate log|sin(theta-c) sin(theta+c)| - 2 log cos(theta).
        // Evaluate end-c directly to retain the very small cut at a<<s.
        const R t=a/s;
        const R width=std::asin(std::sqrt(3.L)*t/
            ((1+std::sqrt(std::max(0.L,1-4*t)))*std::sqrt(1-3*t)));
        auto log_sine=[](R x) {
            if (!x) return R{};
            R value=std::log(2*x)-1;
            for (auto [z,w]:rule) value+=w*std::log(std::sin(x*z)/(x*z));
            return x*value;
        };
        integral={log_sine(width)+log_sine(2*end-width)+2*log_sine(pi/6),pi*width};
    } else if (d<0) {
        // The cut now spans the whole sector. Factor the endpoint
        // logarithm near s=4a using the distance from the threshold.
        const R delta=3*(4*a-s)/(-4*d);
        R re=0;
        for (auto [z,w]:rule) {
            const R x=end*z*z*z*z*z*z, sn=std::sin(x);
            re+=6*w*x/z*(std::log(delta+sn*sn)-2*std::log(std::cos(x)));
        }
        integral={re,pi*end};
    } else {
        for (auto [z,w]:rule) {
            const R c=std::cos(end*z);
            integral+=end*w*std::log1p(s/(4*d*c*c));
        }
    }
    return -2*std::sqrt(3.L)*integral/s;
}
} // namespace

template<bool moments>
static auto integrate_triangle(R p2,R s,R q2,R u,R v,R w) {
    for (R t:{p2,s,q2,u,v,w})
        if (!std::isfinite(t)) throw std::invalid_argument("Nonfinite scalar triangle input");
    if (std::min({u,v,w})<0) throw std::invalid_argument("Negative squared internal mass");
    if ((u==0 && v==0 && p2==0) || (u==0 && w==0 && q2==0) ||
        (v==0 && w==0 && s==0) || (u==0 && p2==v && q2==w) ||
        (v==0 && p2==u && s==w) || (w==0 && q2==u && s==v))
        throw std::domain_error("Infrared divergent triangle requires a Laurent expansion");

    if constexpr (!moments)
        if (p2==s && q2==s && s>0 && u==v && v==w) return symmetric_triangle(s,u);

    // Put the largest timelike cut on the inner variable. A
    // just-closed threshold then sits at t=0 rather than inside
    // the outer interval where two logarithmic roots would coalesce.
    std::array<int,3> order{0,1,2};
    if (p2>s) { std::swap(u,w); std::swap(s,p2); std::swap(order[0],order[2]); }
    if (q2>s) { std::swap(u,v); std::swap(s,q2); std::swap(order[0],order[1]); }
    if (v<w) { std::swap(v,w); std::swap(p2,q2); std::swap(order[1],order[2]); }
    // Work in scaled units. A power of two leaves all exact shells intact.
    const auto largest=std::max({std::abs(p2),std::abs(s),std::abs(q2),u,v,w});
    const R scale=std::scalbn(1.L,std::ilogb(largest));
    p2/=scale; s/=scale; q2/=scale; u/=scale; v/=scale; w/=scale;
    const quadratic start(u,(u-q2)+w,w),finish(u,(u-p2)+v,v);
    const R b=(v-s)-w,l=(v-w)+(q2-p2);
    const quadratic disc(difference(l,l,4*s,u),difference(2*b,l,4*s,start.b),
                         difference(b,b,4*s,w));
    const chart left(start,finish,disc,s,false),right(start,finish,disc,s,true);
    using loop_sewing::integral::unit_rule;
    static const std::array rules{unit_rule(24),unit_rule(48),unit_rule(96),
                                  unit_rule(192),unit_rule(384)};
    if constexpr (moments) {
        std::array<int,3> label{};
        for (int i=0;i<3;++i) label[order[i]]=i;
        triangle_moments prev{};
        for (const auto& rule:rules) {
            auto x=left.moments(rule,b,l,label);
            const auto y=right.moments(rule,b,l,label);
            bool converged=rule.size()>24;
            for (unsigned j=0;j<x.size();++j) {
                x[j]=-x[j]-y[j];
                converged=converged && std::abs(x[j]-prev[j])<=
                    2.e-13L*std::max(.1L,std::abs(x[j]));
            }
            if (converged) {
                for (auto& z:x) z/=scale;
                return x;
            }
            prev=x;
        }
    } else {
        C prev{};
        for (const auto& rule:rules) {
            const C value=-(left.integrate(rule)+right.integrate(rule));
            if (rule.size()>24 && std::isfinite(std::abs(value)) &&
                std::abs(value-prev)<=2.e-13L*std::max(.1L,std::abs(value))) return value/scale;
            prev=value;
        }
    }
    throw std::runtime_error("Finite scalar triangle quadrature did not converge");
}

C finite_triangle(R p2,R s,R q2,R u,R v,R w) {
    return integrate_triangle<false>(p2,s,q2,u,v,w);
}
triangle_moments finite_triangle_moments(R p2,R s,R q2,R u,R v,R w) {
    return integrate_triangle<true>(p2,s,q2,u,v,w);
}
} // namespace hepcat::sm_loop
