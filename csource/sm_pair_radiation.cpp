#include "sm_pair_radiation.hpp"
#include "sm_open_line.hpp"
#include "loop_integral.hpp"
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace hepcat::sm_loop {
namespace {
using R=long double;
using terms=pair_photon_terms<R>;
using loop_sewing::integral::unit_rule;
constexpr R pi=3.141592653589793238462643383279502884L;
R sq(R x) {return x*x;}
R cusp(R y) {return y<1.e-4L?sq(y)*(1-sq(y)/15)/3:y/std::tanh(y)-1;}

struct speeds {
    R ra,rb,a,b,ya,yb;
    explicit speeds(const two_mass_evaluator& k)
        :ra(4*sq(k.beam_mass)/k.s),rb(4*sq(k.m)/k.s),
         a(std::sqrt(1-ra)),b(std::sqrt(1-rb)),
         ya(std::asinh(a/std::sqrt(ra))),yb(std::asinh(b/std::sqrt(rb))) {}
    R mixed(R u) const {
        // Relative rapidity between one member of each pair.
        auto angle=[&](R t) {
            return std::acosh(std::max(R(1),(1-a*b*t)/std::sqrt(ra*rb)));
        };
        return 2*(cusp(angle(u))-cusp(angle(-u)));
    }
};

// Azimuthally averaged squares are polynomials in the beam cosine z
// divided by D^2 (initial), D (interference), or 1 (final). D=1-a^2 z^2.
// External completeness gives two powers of z. Each emitting end adds
// at most one after the common denominator is removed. Only even powers
// survive. Integrate in the basis 1,t,t^2 with t=1-z^2. This resolves
// the narrow collinear peaks without ever subtracting 1-a at z=1.
struct angular_average {
    R r,m0,m1,m2,j;
    angular_average(R mass_fraction,R speed,R rapidity):r(mass_fraction),j(rapidity/speed) {
        const R a2=speed*speed;
        m0=(1/r+j)/2;
        m1=(j-r*m0)/a2;
        m2=(1-2*r*j+r*r*m0)/(a2*a2);
        if (a2<.01L) {
            // Convergent expansion of 1/D^2 near incident threshold.
            m1=m2=0;
            R p=1;
            for (int n=0;n<10;++n) {
                m1+=p*(n+1)*2/((2*n+1)*(2*n+3));
                m2+=p*(n+1)*8/((2*n+1)*(2*n+3)*(2*n+5));
                p*=a2;
            }
        }
    }
    template<class Sample> terms project(Sample sample) const {
        auto even=[&](R z) {
            auto p=sample(z),n=sample(-z);
            return terms{(p.initial+n.initial)/2,(p.final+n.final)/2,
                         (p.interference+n.interference)/2,0};
        };
        const auto end=even(1),mid=even(std::sqrt(.5L)),center=sample(0);
        const R p0=sq(r)*end.initial;
        const R p2=2*(center.initial+p0-2*sq((1+r)/2)*mid.initial);
        const R p1=center.initial-p0-p2;
        const R x0=r*end.interference;
        const R I=m0*p0+m1*p1+m2*p2;
        const R F=(2*center.final+end.final)/3;
        const R X=j*x0+(m2+r*(m1-m2))*(center.interference-x0);
        return {I,F,X,I+F+X};
    }
    terms operator()(const two_mass_evaluator& k,R x,R y) const {
        return project([&](R z) {
            terms q{};
            const int count=z==1?1:4;
            for (int i=0;i<count;++i) {
                const auto a=k.scaled(x,y,z,pi*(i+.25L)/2);
                q.initial+=a.initial/count;
                q.final+=a.final/count;
                q.interference+=a.interference/count;
            }
            return q;
        });
    }
};

// Integral over the normalized photon angle of t/D.
R moment(R v,R r,R y) {
    if (v<.01L) return 2*(1+sq(v)/5+3*sq(sq(v))/35+sq(v)*sq(sq(v))/21)/3;
    return (1-r*y/v)/sq(v);
}

// The interference is odd in the scattering cosine u. Differentiate
// the d-dimensional photon average at fixed four-dimensional Born angles.
// Temporarily integrate the Born direction in d dimensions too, with the
// photon as axis. Then <cos^2(phi)>=1/(2-2 epsilon). Undo the change of
// Born measure in the last term using the fixed-u relative rapidities.
std::pair<R,R> mixed_soft(const speeds& v,R norm,unsigned order) {
    const R A=moment(v.a,v.ra,v.ya),B=moment(v.b,v.rb,v.yb);
    R slope=0;
    for (auto [t,w]:unit_rule(order)) {
        const R q=sq(sq(t)),u=1-q,t2=q*(2-q),log=std::log(4/t2);
        const R ia=t2/(v.ra+sq(v.a)*t2),ib=t2/(v.rb+sq(v.b)*t2);
        slope+=4*t*t*t*w*(-2*v.a*v.b*(log*(ia*B+ib*A)-A*B)-(log-2)*u*v.mixed(u));
    }
    return {-2*norm*v.a*v.b*A*B,norm*slope};
}
} // namespace

terms pair_soft_pole(const two_mass_evaluator& k,R u) {
    const speeds v(k);
    const R factor=-k.born(u)/(4*pi*pi);
    const R i=factor*sq(k.beam_charge)*cusp(2*v.ya);
    const R f=factor*sq(k.final_charge)*cusp(2*v.yb);
    const R x=factor*k.beam_charge*k.final_charge*v.mixed(u);
    return {i,f,x,i+f+x};
}

pair_radiation_rate integrate_pair_radiation(const two_mass_evaluator& k,R mu,unsigned order,R min_pair_mass) {
    if (!(mu>0 && std::isfinite(mu) && order>=8 && order<=256))
        throw std::invalid_argument("Use a positive scale and order between 8 and 256");
    if (!(min_pair_mass>=0 && sq(min_pair_mass)<k.s))
        throw std::invalid_argument("Require 0 <= minimum pair mass < collision energy");
    const R low=std::max(4*sq(k.m),sq(min_pair_mass));
    for (auto pole:{k.mz2,k.mh2}) if (low<=pole && pole<=k.s)
        throw std::domain_error("Photon integration crosses a zero-width neutral pole");
    const speeds v(k);
    const angular_average average(v.ra,v.a,v.ya);
    const auto nodes=unit_rule(order);
    // The same endpoint must be used in the integrated soft term and
    // the resolved remainder. y is the rapidity in the recoiling pair.
    // Compute the rapidity interval directly for a tight energy veto.
    const R wmax=(k.s-low)/k.s,cut=std::sqrt(k.s)*wmax/2;
    const R slow=std::sqrt(1-4*sq(k.m)/low);
    const R span=slow==0?v.yb:std::log1p((k.s-low)/low)/2+
        std::log1p((4*sq(k.m)/low)*wmax/((v.b+slow)*(1+slow)));
    const R flux=v.b/(32*pi*v.a*k.s);
    const R odd=flux*(k.born(1)-k.born(-1))/2;
    pair_radiation_rate out{};
    out.born=flux*(k.born(1)+k.born(-1)+4*k.born(0))/3;
    auto ends=[&](R y,R charge) {
        const R factor=out.born*sq(charge)/(8*pi*pi);
        // Pass the rapidity directly. Converting a near-lightlike speed
        // to a logarithm would discard precision for an electron beam.
        const auto soft=integrated_soft_rapidity(y,y,cut,mu);
        return integrated_photon{0,factor*soft.single_pole,factor*soft.finite};
    };
    out.initial=ends(v.ya,k.beam_charge);
    out.final=ends(v.yb,k.final_charge);
    const auto [h,dh]=mixed_soft(v,k.beam_charge*k.final_charge*odd/(pi*pi),order);
    out.interference={0,-h/2,h*std::log(2*cut/mu)-dh/2};

    // Parametrize the recoiling pair by its rapidity so the threshold
    // and the region of small pair invariant are both resolved. The
    // second projection interchanges the emitting and spectator lines.
    auto& d=out.remainder;
    for (auto [t,wt]:nodes) {
        const R dy=span*(1-t),y0=v.yb-dy,b=std::tanh(y0),rho=1/sq(std::cosh(y0));
        const R w=v.rb*std::sinh(dy)*std::sinh(v.yb+y0);
        const R jac=2*span*(v.rb/rho)*b*wt/w, weight=b/(256*pi*pi*pi*v.a*sq(k.s));
        const angular_average recoil(rho,b,y0);
        auto sum=recoil.project([&](R c) {
            const R large=1+b*std::abs(c);
            const R small=(rho+b*b*(1-c*c))/large;
            auto v0=average(k,k.s*w*(c>0?small:large)/2,k.s*w*(c>0?large:small)/2);
            std::swap(v0.initial,v0.final);
            return v0;
        });
        std::swap(sum.initial,sum.final);
        d.initial+=jac*(weight*sum.initial+2*out.initial.single_pole);
        d.final+=jac*(weight*sum.final+2*out.final.single_pole);
        d.interference+=jac*(weight*sum.interference-h);
    }
    d.total=d.initial+d.final+d.interference;
    out.initial.finite+=d.initial;
    out.final.finite+=d.final;
    out.interference.finite+=d.interference;
    for (auto p:{out.initial,out.final,out.interference}) {
        out.real.single_pole+=p.single_pole;
        out.real.finite+=p.finite;
    }
    if (!std::isfinite(out.real.finite)) throw std::runtime_error("Nonfinite radiation integral");
    return out;
}
} // namespace hepcat::sm_loop
