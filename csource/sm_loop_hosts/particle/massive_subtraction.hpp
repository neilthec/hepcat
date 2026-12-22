#pragma once
#include "host_virtual.hpp"
#include "loop_integral.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <random>
#include <stdexcept>

// Massive external radiators only. Work in the partonic center of mass.
// Every momentum is future directed. Incoming charges change sign.
namespace hepcat::sm_loop::massive_ir {
using R=long double;
using direction=std::array<R,3>;
constexpr R pi=3.141592653589793238462643383279502884L;
inline R square(R x) {return x*x;}
inline R dot(direction x,direction y) {return x[0]*y[0]+x[1]*y[1]+x[2]*y[2];}
inline R cusp(R y) {
    return y<1.e-3L ? square(y)*(1-square(y)/15+2*square(square(y))/315)/3 : y/std::tanh(y)-1;
}
inline R momentum(R q,R a,R b) {
    if (!(q>a+b)) throw std::invalid_argument("Radiation crosses a two-body threshold");
    return std::sqrt((q-a-b)*(q+a+b)*(q-a+b)*(q+a-b))/(2*q);
}
struct leg {
    R mass,k,e;
    direction n;
    leg(R m,R p,direction d):mass(m),k(p),e(std::hypot(m,p)),n(d){}
    R rapidity() const {return std::asinh(k/mass);}
    R lower() const {return square(mass)/(e+k);}
    R projection(direction v) const {
        R d=0;
        for(unsigned j=0;j<3;++j) d+=square(n[j]-v[j]);
        return lower()+k*d/2;
    }
};
struct channel {
    R roots,scale,cut; // cut is the maximum radiated energy in GeV
    std::array<R,4> masses,charge;
    R alpha,alpha_s;
};
struct dipole {
    unsigned a,b;
    R product,weight;
};
struct integrated {
    R pole=0,finite=0;
};
// Interpolate unit velocities on the hyperboloid. Parameter t gives
// w=(u sinh(Y-t)+v sinh(t))/sinh(Y) and u.v=cosh(Y).
// The eikonal cross term becomes coth(Y) dt/(w.n)^2. In 4-2 eps
// dimensions the angular average of the latter has slope 2 y coth(y)
// for w^0=cosh(y), with the same normalization as sm_open_line.cpp.
inline integrated soft(const leg& a,const leg& b,R product,R logcut) {
    const auto Y=std::acosh(std::max(R(1),product/(a.mass*b.mass)));
    if (Y==0) return {};
    const R h=cusp(Y),gamma1=a.e/a.mass,gamma2=b.e/b.mass;
    R slope=0;
    static const auto nodes=loop_sewing::integral::unit_rule(24);
    const unsigned pieces=1+unsigned(Y/4);
    for(unsigned j=0;j<pieces;++j)
        for(auto [x,w]:nodes) {
            const auto t=Y*(j+x)/pieces;
            const auto g=(gamma1*std::sinh(Y-t)+gamma2*std::sinh(t))/std::sinh(Y);
            slope+=w*cusp(std::acosh(std::max(R(1),g)))/pieces;
        }
    return {-h,2*h*(logcut-1)-2*(h+1)*slope+cusp(a.rapidity())+cusp(b.rapidity())};
}

struct born_point {
    channel c;
    std::array<leg,4> p;
    explicit born_point(channel in,R z):c(in),p(make(in,z)) {
        if (!(in.cut>0 && 2*in.cut*in.roots<square(in.roots)-square(p[2].mass+p[3].mass)
              && in.scale>0 && in.alpha>0 && in.alpha_s>=0))
            throw std::invalid_argument("Invalid radiation energy or model input");
    }
    static std::array<leg,4> make(const channel& in,R z) {
        const auto& m=in.masses;
        const R a=momentum(in.roots,m[0],m[1]),b=momentum(in.roots,m[2],m[3]);
        if (!(std::abs(z)<1)) throw std::invalid_argument("Invalid projected scattering cosine");
        const R t=std::sqrt((1-z)*(1+z));
        return {leg(m[0],a,{0,0,1}),leg(m[1],a,{0,0,-1}),
                leg(m[2],b,{t,0,z}),leg(m[3],b,{-t,0,-z})};
    }
    // Use the direction of leg 3 in the rest frame of 3+4, with
    // the axes transported by a rotation-free boost. The direction of
    // the extra massless momentum is unchanged by this boost.
    R recoil(R energy,direction v,R out[5][4]) const {
        const R q=std::sqrt(c.roots*(c.roots-2*energy));
        const R k=momentum(q,p[2].mass,p[3].mass);
        const R sh=-energy/q,ch=std::hypot(1.L,sh);
        for(unsigned i=0;i<2;++i) {
            out[i][0]=p[i].e;
            for(unsigned j=0;j<3;++j) out[i][1+j]=p[i].k*p[i].n[j];
        }
        for(unsigned i=2;i<4;++i) {
            const R e=std::hypot(k,p[i].mass),u=k*dot(p[i].n,v);
            out[i][0]=ch*e+sh*u;
            const R d=sh*(e+sh*u/(1+ch));
            for(unsigned j=0;j<3;++j) out[i][1+j]=k*p[i].n[j]+d*v[j];
        }
        out[4][0]=energy;
        for(unsigned j=0;j<3;++j) out[4][1+j]=energy*v[j];
        return (k/q)/(p[2].k/c.roots);
    }
};

struct emission {
    const born_point& point;
    std::array<dipole,6> pairs{};
    unsigned count=0,axes=0;
    std::array<unsigned,4> axis{};
    integrated sum{};
    emission(const born_point& x,const host_virtual& loop,bool strong):point(x) {
        const auto& p=x.p;
        const auto& c=x.c;
        const R logcut=std::log(2*c.cut/c.scale);
        std::array<bool,4> active{};
        unsigned pair=0;
        for(unsigned i=0;i<4;++i) for(unsigned j=i+1;j<4;++j,++pair) {
            const auto weight=strong ? -c.alpha_s*loop.color[pair]/pi :
                -c.alpha*c.charge[i]*c.charge[j]*loop.born/pi;
            if (!weight) continue;
            if (!(p[i].mass>0 && p[j].mass>0))
                throw std::invalid_argument("Collinear subtraction required for a massless emitter");
            const R d=p[i].e*p[j].projection(p[i].n)+p[i].lower()*p[j].k*dot(p[i].n,p[j].n);
            active[i]=active[j]=true;
            pairs[count++]={i,j,d,weight};
            const auto term=soft(p[i],p[j],d,logcut);
            sum.pole+=weight*term.pole;
            sum.finite+=weight*term.finite;
        }
        for(unsigned i=0;i<4;++i) if(active[i]) axis[axes++]=i;
    }
    // E^2 times the soft real-emission spin sum divided by 4 pi^2.
    R local(direction v) const {
        const auto& p=point.p;
        R f=0;
        for(unsigned l=0;l<count;++l) {
            const auto& d=pairs[l];
            const R a=p[d.a].projection(v),b=p[d.b].projection(v);
            f+=d.weight*(2*d.product/(a*b)-square(p[d.a].mass/a)-square(p[d.b].mass/b));
        }
        return f;
    }
    // Draw from a mixture of 1/(1-beta cos(theta)) distributions.
    // Evaluate the complete mixture density for every event.
    direction draw(unsigned which,R u,R phi) const {
        const auto& a=point.p[axis[which]];
        const auto t=a.lower()/a.k*std::expm1(2*a.rapidity()*u);
        const auto s=std::sqrt(std::max(0.L,t*(2-t)));
        const auto x=s*std::cos(phi),y=s*std::sin(phi);
        return {(1-t)*a.n[0]+x*a.n[2],y,(1-t)*a.n[2]-x*a.n[0]};
    }
    R density(direction v) const {
        R d=0;
        for(unsigned a=0;a<axes;++a) {
            const auto& l=point.p[axis[a]];
            d+=l.k/(l.rapidity()*l.projection(v));
        }
        return d/axes;
    }
    template<class Real>
    R remainder_at(R fraction,direction v,Real real) const {
        R lab[5][4];
        const auto energy=point.c.cut*fraction;
        const auto jac=point.recoil(energy,v,lab);
        const auto r=jac*square(energy/(2*pi))*real(lab);
        if (!(std::isfinite(r) && r>=0)) throw std::runtime_error("Invalid radiation weight");
        return (r-local(v))/fraction;
    }
    // Random shifts in all three coordinates. Each radiator is sampled
    // separately to cover collinear cones of widely different sizes.
    template<class Real>
    R remainder(unsigned n,std::uint64_t seed,Real real) const {
        if (!axes || !n) throw std::invalid_argument("Missing real-emission sample");
        std::mt19937_64 rng(seed);
        const auto u=[&] {return std::generate_canonical<R,48>(rng);};
        const R a=u(),b=u(),c=u();
        R value=0;
        for(unsigned j=0;j<n;++j) {
            R w=std::fmod(a+(j+.5L)/n,1.L);
            if (w==0) w=std::numeric_limits<R>::epsilon();
            const R h=std::fmod(b+j*.75487766624669276005L,1.L);
            const R phi=2*pi*std::fmod(c+j*.56984029099805326591L,1.L);
            for(unsigned i=0;i<axes;++i) {
                const auto v=draw(i,h,phi);
                value+=remainder_at(w,v,real)/density(v);
            }
        }
        return value/(n*axes);
    }
};
} // namespace hepcat::sm_loop::massive_ir
