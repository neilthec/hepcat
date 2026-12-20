#include "sm_initial.hpp"
#include "reduce.hpp"
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace hepcat::sm_loop::initial {
namespace {
using loop_sewing::integral::inner;
constexpr auto number=[](long n) { return real(n); };
const real pi=std::acos(-1.L);
void require(bool ok,const char* msg) {
    if (!ok) throw std::invalid_argument(msg);
}

// Use the same kernel for numerical evaluation and exact expression export.
struct symbolic {
    Algebra& a;
    Id id;
    symbolic operator+(symbolic b) const { return {a,a.add({id,b.id})}; }
    symbolic operator*(symbolic b) const { return {a,a.mul({id,b.id})}; }
    symbolic operator-(symbolic b) const { return *this+symbolic{a,a.integer(-1)}*b; }
    symbolic operator/(symbolic b) const { return *this*symbolic{a,a.pow(b.id,-1)}; }
};
struct exact {
    Algebra& a;
    symbolic operator()(long n) const { return {a,a.integer(n)}; }
    symbolic var(const char* x) const { return {a,a.atom(x)}; }
    symbolic log(symbolic x) const { return {a,a.call("Log",{x.id})}; }
};

// Signed color correlation b already contains T_parent.T_spectator.
// Divide each splitting operator by the *reduced* parent's Casimir.
// Catani and Seymour, hep-ph/9605323, Eqs. (5.39-41, 5.65-68, 5.145-148).
template<class T,class Num>
T kernel(topology kind,transition type,T x,T r,T z,T w,T b,T linear,unsigned nc,Num n) {
    const auto one=n(1),two=n(2),ca=n(nc),cf=(ca-one/ca)/two;
    if (kind==topology::final_initial) {
        switch (type) {
        case transition::qg: return (two/(w+r)-one-z)*b;
        case transition::gg: return two*((one/(w+r)+one/(z+r)-two)*b+two*z*w*linear);
        case transition::qq: return (b-n(4)*z*w*linear)/(two*ca);
        default: throw std::invalid_argument("Order a final quark before its radiated gluon");
        }
    }
    const auto soft=kind==topology::initial_initial ? r : r+z;
    switch (type) {
    case transition::qq: return (two/soft-one-x)*b;
    case transition::gq: return (one-two*x*r)*b/(two*cf);
    case transition::qg: return cf/ca*(x*b+n(4)*r/x*linear);
    case transition::gg: return two*((one/soft-one+x*r)*b+two*r/x*linear);
    }
    throw std::invalid_argument("Unknown initial transition");
}
dipoles::splitting final_type(transition type) {
    switch (type) {
    case transition::qg: return dipoles::splitting::qg;
    case transition::gg: return dipoles::splitting::gg;
    case transition::qq: return dipoles::splitting::qqbar;
    default: throw std::invalid_argument("Order a final quark before its radiated gluon");
    }
}

// Boost all final momenta, including massive and colorless ones. T is the
// sum of the old recoil K and the new recoil P. Both have square x*sik.
void recoil(event& out,const dyad& i,const dyad& j,const dyad& k,real x,real sik) {
    dyad K,P,T;
    for (unsigned a=0;a<4;++a) {
        K[a]=i[a]+k[a]-j[a];
        P[a]=x*i[a]+k[a];
        T[a]=K[a]+P[a];
    }
    const real tt=inner(T,T).real();
    require(tt>0,"Expected a timelike recoil");
    const auto boost=[&](dyad& q) {
        const real c=2*inner(q,T).real()/tt, d=2*inner(q,K).real()/(x*sik);
        for (unsigned a=0;a<4;++a) q[a]+=d*P[a]-c*T[a];
    };
    for (unsigned a=out.beams;a<out.colored.size();++a) boost(out.colored[a].p);
    for (auto& q:out.colorless) boost(q);
}

channel reduce_event(const event& in,unsigned i,unsigned j,unsigned k,
                     transition type,leg parent) {
    const bool a=i<in.beams, b=k<in.beams;
    const auto kind=a ? (b ? topology::initial_initial : topology::initial_final)
                      : (b ? topology::final_initial : topology::final_final);
    const auto& p=in.colored[i].p;
    const auto& q=in.colored[j].p;
    const auto& s=in.colored[k].p;
    // Reuse the stable spinor products and projected transverse direction
    // of the final-state map. For IF the pair defining that plane is (j,k).
    auto m=a&&!b ? dipoles::map(q,s,p) : dipoles::map(p,q,s);
    real r=0, sik=0;
    if (a && b) {
        sik=m.zi*m.sij*((1-m.y)/m.y);
        const real v=m.sij/sik, w=m.zj/m.zi;
        r=v+w;
        const real norm=std::sqrt(m.sij*w);
        for (unsigned l=0;l<4;++l) {
            m.parent[l]=(1-r)*p[l];
            m.spectator[l]=s[l];
            m.polarization[l]=(q[l]-v*s[l]-w*p[l])/norm;
        }
    } else if (a || b) {
        r=m.y/(1-m.y);
        if (a) m.sij=m.zi*m.sij/r;
        for (unsigned l=0;l<4;++l) {
            m.parent[l]=a ? (1-r)*p[l] : p[l]+q[l]-r*s[l];
            m.spectator[l]=b ? (1-r)*s[l] : s[l]+q[l]-r*p[l];
        }
    }
    require(r>=0 && r<1,"Initial dipole requires a positive mapped beam fraction");
    auto out=in;
    parent.p=m.parent;
    out.colored[i]=parent;
    out.colored[k].p=m.spectator;
    out.colored.erase(out.colored.begin()+j);
    if (a && b) recoil(out,p,q,s,1-r,sik);
    return {kind,type,i,j,k,i-(i>j),k-(k>j),std::move(out),m,1-r,r};
}

// Finite MSbar insertions and the complete DGLAP distribution. Delta terms
// correspond to applying the plus prescription to the ENTIRE 'plus' entry.
// Eqs. (5.156), (8.32-35), (10.24-25) of hep-ph/9605323.
template<class T,class Num>
kernels<T> distributions(transition type,T x,T r,T lr,T lx,T pi2,unsigned nf,
                         unsigned nc,Num n) {
    const auto zero=n(0), one=n(1), two=n(2), ca=n(nc), cf=(ca-one/ca)/two;
    const bool qq=type==transition::qq, gg=type==transition::gg;
    const auto c=qq ? cf : (gg ? ca : zero);
    const auto reg=qq ? zero-cf*(one+x) :
                   gg ? two*ca*(r/x-one+x*r) :
                   type==transition::qg ? cf*(one+r*r)/x : (one-two*x*r)/two;
    const auto eps=qq ? cf*r : gg ? zero : type==transition::qg ? cf*x : x*r;
    const auto gamma=qq ? n(3)*cf/two : gg ? n(11)*ca/n(6)-n(nf)/n(3) : zero;
    const auto constant=qq ? cf*(pi2-n(5)) :
                        gg ? ca*(pi2-n(50)/n(9))+n(8)*n(nf)/n(9) : zero;
    return {{reg,two*c/r,gamma},
            {reg*(lr-lx)+eps,two*c*(lr-lx)/r,constant},
            {reg*lr,two*c*lr/r,zero-c*pi2/n(3)},
            {zero,qq||gg ? one/r : zero,qq||gg ? one : zero}};
}
} // namespace

real local(const channel& d,real alpha_s,const dipoles::correlations& corr,unsigned nc) {
    const auto& m=d.momenta;
    const auto& [color,linear]=corr;
    if (d.kind==topology::final_final)
        return dipoles::local(final_type(d.type),m,alpha_s,color,linear,nc);
    const bool gluon=d.kind==topology::final_initial ? d.type!=transition::qg
                             : d.type==transition::qg || d.type==transition::gg;
    require(nc>=2 && alpha_s>=0 && std::isfinite(alpha_s) && std::isfinite(color) &&
            d.x>0 && d.r>0 && m.sij>0 && (!gluon || (linear && std::isfinite(*linear))),
            "Invalid initial dipole or missing gluon polarization correlation");
    const auto w=kernel(d.kind,d.type,d.x,d.r,m.zi,m.zj,color,linear.value_or(0),nc,number);
    return -8*pi*alpha_s*w/(m.sij*d.x);
}

amp_expression local_formula(topology kind,transition type,unsigned nc) {
    if (kind==topology::final_final) return dipoles::local_formula(final_type(type),nc);
    require(nc>=2,"Expected SU(N) with N>=2");
    Algebra a;
    const exact n{a};
    const auto x=n.var("x"), z=n.var(kind==topology::initial_final ? "u" : "zi");
    const auto w=kernel(kind,type,x,n(1)-x,z,n(1)-z,n.var("Bik"),n.var("Blinear"),nc,n);
    const auto value=n(-8)*n.var("Pi")*n.var("alphaS")*w/(x*n.var("sij"));
    return amp_expression(a,value.id,{"0","0","0"});
}

real subtractor(const event& in,real alpha_s,const born_evaluator& eval,unsigned nc) {
    const auto& legs=in.colored;
    require(in.beams<=2 && in.beams<legs.size() && legs.size()>=3 && eval &&
            nc>=2 && std::isfinite(alpha_s) && alpha_s>=0,
            "Invalid event, coupling, colors or reduced Born evaluator");
    const auto g=parton::gluon;
    real result=0;
    for (unsigned i=0;i<legs.size();++i) for (unsigned j=in.beams;j<legs.size();++j) {
        if (i==j) continue;
        const auto& a=legs[i];
        const auto& b=legs[j];
        auto parent=a;
        transition type;
        if (i<in.beams) {
            if (b.type==g) type=a.type==g ? transition::gg : transition::qq;
            else if (a.type==g) {
                type=transition::gq;
                parent.type=b.type==parton::quark ? parton::antiquark : parton::quark;
                parent.flavor=b.flavor;
            } else if (a.type==b.type && a.flavor==b.flavor) {
                type=transition::qg;
                parent={g,0,{}};
            } else continue;
        } else if (a.type!=g && b.type==g) type=transition::qg;
        else if (i<j && a.type==g && b.type==g) type=transition::gg;
        else if (i<j && a.type!=g && b.type!=g && a.type!=b.type && a.flavor==b.flavor) {
            type=transition::qq;
            parent={g,0,{}};
        } else continue;
        for (unsigned k=0;k<legs.size();++k) if (k!=i && k!=j) {
            const auto d=reduce_event(in,i,j,k,type,parent);
            result+=local(d,alpha_s,eval(d),nc);
        }
    }
    return result;
}

kernels<real> pdf_kernels(transition type,real x,unsigned nf,unsigned nc) {
    require(nc>=2 && x>0 && x<1,"Expected an interior PDF node and SU(N) with N>=2");
    return distributions(type,x,1-x,std::log1p(-x),std::log(x),pi*pi,nf,nc,number);
}

kernels<amp_expression> pdf_formula(transition type,unsigned nf,unsigned nc) {
    require(nc>=2,"Expected SU(N) with N>=2");
    Algebra a;
    const exact n{a};
    const auto x=n.var("x"),r=n(1)-x;
    const auto k=distributions(type,x,r,n.log(r),n.log(x),n.var("Pi")*n.var("Pi"),nf,nc,n);
    const auto expr=[&](symbolic v){ return amp_expression(a,v.id,{"0","0"}); };
    const auto dist=[&](distribution<symbolic> d){
        return distribution<amp_expression>{expr(d.regular),expr(d.plus),expr(d.delta)};
    };
    return {dist(k.splitting),dist(k.kbar),dist(k.ktilde),dist(k.final)};
}

weights pdf_weights(const std::vector<parton>& types,unsigned beams,unsigned emitter,
                    const std::vector<dipoles::pair>& pairs,real born,real muF2,
                    unsigned nf,unsigned nc) {
    require(beams<=2 && emitter<beams && beams<=types.size(),"Invalid incoming parton index");
    // Also check that every color pair is present and satisfies color conservation.
    dipoles::integrated(types,pairs,born,muF2,nf,nc);
    const real c=types[emitter]==parton::gluon ? real(nc) : (real(nc)-1.L/nc)/2;
    weights w{born,0,0,0};
    for (const auto& p:pairs) if (p.i==emitter || p.k==emitter) {
        const auto other=p.i==emitter ? p.k : p.i;
        if (other<beams) w.other_beam+=p.color/c;
        else {
            const real gamma=types[other]==parton::gluon ? 11.L/6-real(nf)/(3*nc) : 1.5L;
            w.final+=p.color*gamma;
        }
        w.scale+=p.color/c*std::log(muF2/p.invariant);
    }
    return w;
}

real convolution(const kernels<real>& k,weights u,weights v) {
    const auto apply=[](distribution<real> d,real x,real one) {
        return d.regular*x + d.plus*(x-one) + d.delta*one;
    };
    return apply(k.kbar,u.born,v.born)-apply(k.ktilde,u.other_beam,v.other_beam)
        +apply(k.final,u.final,v.final)+apply(k.splitting,u.scale,v.scale);
}
} // namespace hepcat::sm_loop::initial
