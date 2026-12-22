#pragma once
#include "massive_subtraction.hpp"
#include <limits>

// Finite change of real-emission measurement. No loop values or matrix
// elements from an external generator enter this integral.
namespace hepcat::sm_loop::massive_ir::tagged {
struct cuts {
    R cosine, radius, pt;
    bool inclusive;       // two central tagged jets, allow a third jet
    R minimum_pair;       // radiative return guard, for annihilating quarks
    bool color_beam;      // exclude the incident collinear region in the increment
    bool exchange;        // zero-width beam decay possible
    bool resolved=false;  // extra gluon need not merge above the veto
    bool quark_beams=false;
    bool central=false;
};
struct result { R pb, error; };

inline bool near(const R *p,const R *k,R radius) {
    const R den=std::hypot(p[1],p[2])*std::hypot(k[1],k[2]);
    if (!(den>0)) return false;
    const R c=(p[1]*k[1]+p[2]*k[2])/den;
    if (c<=std::cos(radius)) return false;
    const R dy=std::atanh(p[3]/p[0])-std::atanh(k[3]/k[0]);
    return square(dy)+square(std::acos(std::min(1.L,c)))<square(radius);
}
// Three daughters sum to zero transverse momentum. For R<=1, any
// pair within R has positive transverse dot product. The remaining
// particle has the largest pT, so the close pair is unique. Anti-kt
// then adds their momenta. Merging both tags loses the second tag.
inline bool accepts(const cuts& c,const R p[5][4]) {
    const bool a=near(p[2],p[4],c.radius),b=near(p[3],p[4],c.radius);
    if (c.inclusive || c.resolved) {
        if (near(p[2],p[3],c.radius)) return false;
        for (int i:{2,3}) {
            const bool join=i==2?a:b;
            const R x=p[i][1]+join*p[4][1],y=p[i][2]+join*p[4][2],z=p[i][3]+join*p[4][3];
            const R t2=x*x+y*y;
            if (t2<square(c.pt) ||
                ((c.inclusive || c.central) && square(z)>=square(c.cosine)*(t2+square(z)))) return false;
        }
        if (c.inclusive) return true;
    }
    if (!c.resolved && !a && !b) return false;
    // Keep the input measurement and beam factorization unchanged in
    // both incident collinear limits. Never integrate across a zero-width
    // exchange pole in the extra hard region.
    if (c.color_beam && std::abs(p[4][3])>=.95L*p[4][0]) return false;
    if (c.exchange) for (int i:{0,1}) for (int j:{2,3}) {
        R t=square(p[i][0]-p[j][0]);
        for (int d=1;d<4;++d) t-=square(p[i][d]-p[j][d]);
        if (t>=-.001L*square(p[0][0]+p[1][0])) return false;
    }
    return true;
}

// Direction density with respect to dOmega/(4 pi). The two axes
// are the opposite quark directions in the pair rest frame. The
// rotation-free boost back to the lab leaves the emission axis fixed.
template<class Real>
inline result sample(const channel& in,const cuts& c,unsigned draws,unsigned seed,Real real) {
    const R Q=in.roots,x0=2*in.cut/Q;
    const R end=1-square(std::max(c.minimum_pair,in.masses[2]+in.masses[3])/Q);
    const R cut=c.cosine;
    if (!(draws>1 && cut>0 && cut<1 && c.radius>0 && c.radius<=1 && end>x0 &&
          !(c.inclusive && c.resolved) && (!c.resolved || c.pt>0) &&
          (!c.quark_beams || (in.masses[0]>0 && in.masses[1]>0)) &&
          in.masses[2]>0 && in.masses[3]>0 && x0>0))
        throw std::invalid_argument("Invalid tagged-jet measurement");
    const R k=momentum(Q,in.masses[2],in.masses[3]);
    if (c.inclusive && !(c.pt>0 && c.pt<k*std::sqrt(1-cut*cut)))
        throw std::invalid_argument("The jet threshold would modify the Born acceptance");
    const R flux=389379338.L*k/(16*pi*Q*Q*momentum(Q,in.masses[0],in.masses[1]));
    std::mt19937_64 rng(seed);
    auto rand01=[&]{return (R(rng()>>12)+.5L)/4503599627370496.L;};
    const auto point=[&](R x,R z,bool below) -> R {
        const born_point b(in,z);
        // For resolved events include the two incoming directions
        // when a massive quark beam can radiate. Use the same mixture
        // for the sampling density, including overlapping cones.
        const unsigned axes=c.quark_beams && c.resolved?4:2;
        const unsigned i=4-axes+unsigned(axes*rand01());
        const auto& l=b.p[i];
        const R t=l.lower()/l.k*std::expm1(2*l.rapidity()*rand01());
        const R r=std::sqrt(std::max(0.L,t*(2-t))),phi=2*pi*rand01();
        const R u=r*std::cos(phi);
        const direction v{(1-t)*l.n[0]+u*l.n[2],r*std::sin(phi),(1-t)*l.n[2]-u*l.n[0]};
        R p[5][4];
        const R E=Q*x/2,jac=b.recoil(E,v,p);
        const int change=int(accepts(c,p))-int(below && std::abs(z)<cut);
        if (!change) return 0;
        R density=0;
        for (unsigned j=4-axes;j<4;++j) {
            const auto& q=b.p[j];
            density+=q.k/(axes*q.rapidity()*q.projection(v));
        }
        const R weight=real(p);
        if (!(weight>=0 && std::isfinite(weight))) throw std::runtime_error("Invalid tagged real weight");
        return change*jac*square(E/(2*pi))*weight/density;
    };
    const R span=std::log(end/x0),width=c.inclusive?1:cut;
    R mean=0,m2=0;
    for (unsigned n=0;n<draws;++n) {
        const R x=x0*std::exp(span*rand01()),z=width*(2*rand01()-1);
        R w=span*width*point(x,z,false);
        if (c.inclusive) {
            // Below the separator only cut migrations contribute. Draw
            // |z| from a mixture with full support and a second component
            // concentrated within O(x) of the angular boundary.
            const R y=x0*rand01(),margin=std::max(4*y,4*std::numeric_limits<R>::epsilon());
            const R lo=std::max(0.L,cut-margin),hi=std::min(1.L,cut+margin);
            const R t=rand01()<.5L?rand01():lo+(hi-lo)*rand01();
            const R den=.5L+(lo<=t && t<=hi?.5L/(hi-lo):0);
            const R angle=rand01()<.5L?t:-t;
            w+=x0*point(y,angle,true)/(y*den);
        }
        if (!std::isfinite(w)) throw std::runtime_error("Nonfinite change of jet measurement");
        const R delta=w-mean;
        mean+=delta/(n+1);
        m2+=delta*(w-mean);
    }
    return {flux*mean,flux*std::sqrt(m2/draws/(draws-1))};
}
} // namespace hepcat::sm_loop::massive_ir::tagged
