#pragma once
#include "gluon_beam.hpp"
#include "gluon_jets.hpp"
#include "tagged_jets.hpp"

// One massive fermion line and one or two external gluons with at least
// one resolved final jet. Model 1 has no massless quarks. The accepted
// real channel therefore adds one gluon, with no g -> massless pair.
// Two-cutoff slicing follows the same normalization as gluon_jets.hpp.
namespace hepcat::sm_loop::massive_ir {
namespace final_jets {
struct cuts {
    R cosine,pt,radius,soft,collinear;
    std::array<bool,4> gluon,quark,photon;
};

inline R pt2(const R* p) {return square(p[1])+square(p[2]);}
inline R invariant(const R* p,const R* q) {
    return 2*(p[0]*q[0]-p[1]*q[1]-p[2]*q[2]-p[3]*q[3]);
}

// Jet clustering can shift the measured angle outside the projected
// Born bin. Generate the entire angular range for the hard contribution.
inline bool accepts(const cuts& c,const channel& b,const R p[5][4]) {
    const auto hard=square(b.roots)*c.collinear;
    for (unsigned i=0;i<4;++i) {
        if (c.gluon[i]) {
            if (i>=2 && (2*p[i][0]<=c.soft*b.roots || pt2(p[i])<pt2(p[4]))) return false;
            if (invariant(p[i],p[4])<=hard) return false;
            for (unsigned j=2;j<4;++j)
                if (j>i && c.gluon[j] && invariant(p[i],p[j])<=hard) return false;
        }
        if (c.photon[i] && i>=2 && p[i][0]<=b.cut) return false;
        // A massive electroweak boson can decay into the observed
        // quark and a real internal quark, even inside a merged jet.
        // Exclude the nearly resonant edge as well as the exact pole.
        if (!c.quark[i] && b.masses[i]>0)
            for (unsigned j=i<2?2:0;j<(i<2?4:2);++j)
                if (c.quark[j] && invariant(p[i],p[j])<=square(b.masses[i])+square(b.masses[j])+square(c.pt))
                    return false;
    }
    // Leg 5 has smallest pT among identical final gluons. This sector
    // cancels exactly the additional real symmetry factor. For R<=1
    // at most one pair is close in a three-particle CM event.
    const auto colored=[&](int i){return c.gluon[i] || c.quark[i];};
    if (colored(2) && colored(3) && tagged::near(p[2],p[3],c.radius)) return false;
    R a[2][4]{};
    bool merged=false;
    for (int j=2;j<4;++j) {
        const bool join=colored(j) && tagged::near(p[j],p[4],c.radius);
        merged|=join;
        for (int k=0;k<4;++k) a[j-2][k]=p[j][k]+(join?p[4][k]:0);
        if (colored(j) && pt2(a[j-2])<=square(c.pt)) return false;
    }
    if (!merged && pt2(p[4])>square(c.pt)) return false;
    // Boost the first tag into the pair CM, keeping axes fixed.
    R e=a[0][0]+a[1][0],k2=0,kp=0;
    for (int j=1;j<4;++j) {
        R k=a[0][j]+a[1][j];
        k2+=k*k;
        kp+=k*a[0][j];
    }
    const R q=std::sqrt(e*e-k2),coef=(kp/(e+q)-a[0][0])/q;
    const auto v=[&](int j){return a[0][j]+coef*(a[0][j]+a[1][j]);};
    return square(v(3))<square(c.cosine)*(square(v(1))+square(v(2))+square(v(3)));
}

// Soft integral for a pair, per -alpha_s <Ti.Tj>/pi. Handle either
// ordering of timelike and lightlike legs. L=log(delta_s sqrt(s)/mu).
inline integrated pair_term(const leg& a,const leg& b,R L,R& second) {
    second=0;
    const R prod=a.e*b.projection(a.n)+a.lower()*b.k*dot(a.n,b.n);
    if (a.mass && b.mass) return soft(a,b,prod,L);
    if (a.mass || b.mass) {
        const auto& q=a.mass?a:b;
        const auto& g=a.mass?b:a;
        const R H=std::log(q.projection(g.n)/q.mass);
        second=.5L;
        return {.5L-L-H,square(L+H)-L+1+cusp(q.rapidity())-2*mixed_slope(q,H)+pi*pi/12};
    }
    const auto r=prod/(2*a.e*b.e),l=std::log(r);
    second=1;
    return {-2*L-l,2*L*L+2*L*l+square(l)/2+gluon_jets::dilog(1-r)-pi*pi/6};
}
// A hard gluon close to a quark beam can return the invariant mass
// of the recoiling pair to the mass of the opposite boson. The accepted
// strip in -t then starts at pT_min^2 and can be extremely narrow.
// Add a proposal for this strip. The ordinary proposal keeps its full
// support, including hard events away from the beam and both soft edges.
struct transfer_map {
    const born_point& born;
    R start, end, floor, center=0, cone=0, regulator=0, slope=0;
    unsigned boson=0, incoming=1, outgoing=3;
    R share=0;

    transfer_map(const born_point& b,const cuts& c,R xmax)
        :born(b),start(c.soft),end(xmax),floor(square(c.pt)) {
        boson=c.quark[0]?1:0;
        incoming=1-boson;
        outgoing=c.quark[2]?2:3;
        if (!c.quark[incoming] || c.quark[boson] || !c.quark[outgoing] ||
            !c.gluon[5-outgoing]) return;
        const auto& beam=b.p[incoming];
        const R Q=b.c.roots,M=b.p[boson].mass;
        if (beam.mass<=0 || M<=beam.mass+b.p[outgoing].mass || floor<=0) return;
        center=1-square(M/Q);
        if (!(start<center && center<end)) return;
        // y = (1 - cos(theta_beam,g))/2. At x=center the unresolved
        // gluon pT is Q x sqrt(y(1-y)). Allow twice the nominal angle.
        cone=std::min(1.L,4*floor/square(Q*center));
        regulator=beam.lower()/(2*beam.k);
        slope=std::log1p(cone/regulator);
        share=.3L;
    }

    R width(R y) const {
        return 2*(floor/square(born.c.roots)+std::sqrt((1-center)*y));
    }
    R energy_fraction(R y,R u) const {
        const R w=width(y),lo=std::atan((start-center)/w),hi=std::atan((end-center)/w);
        return center+w*std::tan(lo+u*(hi-lo));
    }

    // Boost the incoming boson to the 34 rest frame. In that frame
    // T = -(p_boson - p_quark)^2 = offset - span cos(theta*).
    struct interval {
        R vx,vz,k,offset,span,lo,hi;
    };
    interval limits(R x,R y,R momentum34) const {
        const auto& a=born.p[boson];
        const R sign=a.n[2],m=born.p[outgoing].mass;
        const R sh=x/(2*std::sqrt(1-x)),ch=std::hypot(1.L,sh);
        const R sn=2*std::sqrt(y*(1-y)),cs=2*y-1;
        const R delta=sh*(a.e+cs*a.k*sh/(1+ch));
        const R vx=sn*delta,vz=sign*(a.k+cs*delta),k=std::hypot(vx,vz);
        const R energy=ch*a.e+sh*a.k*cs;
        const R offset=2*energy*std::hypot(momentum34,m)-square(a.mass)-square(m);
        const R span=2*k*momentum34;
        return {vx,vz,k,offset,span,std::max(floor,offset-span),offset+span};
    }
    // Draw T with density proportional to 1/(T + m_in^2)^2. An
    // empty interval contributes zero. Never renormalize after a cut.
    bool orient(R x,R y,R momentum34,R u,R phi,R& z,direction& dir) const {
        const auto a=limits(x,y,momentum34);
        if (!(a.lo<a.hi)) return false;
        const R m2=square(born.p[incoming].mass);
        const R f=u*(a.hi-a.lo)/(a.hi+m2);
        const R T=a.lo+(a.lo+m2)*f/(1-f);
        const R ct=std::clamp((a.offset-T)/a.span,-1.L,1.L),st=std::sqrt(1-ct*ct);
        // Rotate both directions so the first final tag lies in the
        // positive x-z half-plane, as required by born_point::recoil.
        const R sign=outgoing==2?1:-1;
        const R tx=sign*(ct*a.vx+st*std::cos(phi)*a.vz)/a.k,ty=sign*st*std::sin(phi);
        z=sign*(ct*a.vz-st*std::cos(phi)*a.vx)/a.k;
        const R norm=std::hypot(tx,ty);
        if (!(norm>0 && std::abs(z)<1)) return false;
        const R sn=2*std::sqrt(y*(1-y));
        dir={sn*tx/norm,-sn*ty/norm,born.p[boson].n[2]*(2*y-1)};
        return true;
    }
    // Joint density relative to dx times two normalized solid angles.
    // The two-body angular Jacobian is 2*span. Evaluate this density
    // for events from either proposal, including the ordinary one.
    R density(R x,R momentum34,direction dir,const R lab[5][4]) const {
        const R y=(square(dir[0])+square(dir[1])+square(dir[2]-born.p[incoming].n[2]))/4;
        if (y>=cone) return 0;
        const auto a=limits(x,y,momentum34);
        if (!(a.lo<a.hi)) return 0;
        const R w=width(y),angle=std::atan((end-center)/w)-std::atan((start-center)/w);
        const R pdf=w/((square(x-center)+square(w))*angle*(regulator+y)*slope);
        const R T=invariant(lab[boson],lab[outgoing])-square(born.p[boson].mass)
                   -square(born.p[outgoing].mass);
        const R m2=square(born.p[incoming].mass);
        return pdf*2*a.span*(a.lo+m2)*(a.hi+m2)/((a.hi-a.lo)*square(T+m2));
    }
};

} // namespace final_jets

class gluon_final {
    const model& sm;
    const born_point& b;
    const host_virtual& v;
    const final_jets::cuts c{hc_cut,hc_pt,hc_radius,hc_ds,hc_dc,
        {hc_is_g[0],hc_is_g[1],hc_is_g[2],hc_is_g[3]},
        {hc_is_q[0],hc_is_q[1],hc_is_q[2],hc_is_q[3]},
        {hc_is_tag_photon[0],hc_is_tag_photon[1],hc_is_tag_photon[2],hc_is_tag_photon[3]}};
    // The only crossed gluon beam here is g q -> g q. The reduced
    // invariant is m_q^2+z(s-m_q^2). Impose the same pT cut at that
    // invariant. The phase-space ratio multiplies the flux ratio 1/z.
    R beam_convolution() const {
        if (!c.gluon[0]) return 0;
        static const gluon_beam_tree tree(sm);
        const auto Q=b.c.roots,m=b.p[1].mass,t=b.p[2].n[2],s=square(Q);
        const auto pt=c.pt/std::sqrt(1-square(t));
        const auto end=(square(pt+std::hypot(pt,m))-square(m))/(s-square(m));
        const auto upper=1-c.soft*Q/(2*b.p[0].e);
        if (end>=upper) return 0;
        const auto logit=[](R z){return std::log(z)-std::log1p(-z);};
        const R lo=logit(end),range=logit(upper)-lo;
        static const auto rule=loop_sewing::integral::unit_rule(8);
        const unsigned pieces=1+unsigned(range/3);
        R total=0;
        for (unsigned i=0;i<pieces;++i) for (auto [x,w]:rule) {
            const auto z=1/(1+std::exp(-lo-range*(i+x)/pieces)),u=1-z;
            const R q2=square(m)+z*(s-square(m));
            // d z = z(1-z) d logit(z).
            total+=w*(square(z)+square(u)+square(u*z))*s/q2*tree(q2,t)*
                std::log(c.collinear*u*s/square(b.c.scale));
        }
        return 3*b.c.alpha_s/pi*total*range/pieces;
    }
public:
    integrated sum{};
    R double_pole=0;
    gluon_final(const model& m,const born_point& p,const host_virtual& virt)
        :sm(m),b(p),v(virt) {
        const R L=std::log(c.soft*b.c.roots/b.c.scale);
        unsigned n=0;
        for (unsigned i=0;i<4;++i) {
            for (unsigned j=i+1;j<4;++j,++n) {
                const auto weight=-b.c.alpha_s*v.color[n]/pi;
                if (!weight) continue;
                R second=0;
                const auto a=final_jets::pair_term(b.p[i],b.p[j],L,second);
                sum.pole+=weight*a.pole;
                sum.finite+=weight*a.finite;
                double_pole+=weight*second;
            }
            if (c.gluon[i]) {
                // E_soft / E_parent, including massive recoil. The
                // collinear slice uses s_ij < delta_c s in every frame.
                const R l=std::log(c.soft*b.c.roots/(2*b.p[i].e));
                const R norm=b.c.alpha_s*v.born/(2*pi),P=5.5L+6*l;
                sum.pole+=norm*P;
                if (i>=2) sum.finite+=norm*(3*(67.L/18-pi*pi/3-square(l))-
                    P*std::log(c.collinear*square(b.c.roots/b.c.scale)));
            }
        }
    }

    R local(direction n) const {
        R result=0;
        unsigned k=0;
        for (unsigned i=0;i<4;++i) for(unsigned j=i+1;j<4;++j,++k) if (v.color[k]) {
            const auto& a=b.p[i];const auto& d=b.p[j];
            const R prod=a.e*d.projection(a.n)+a.lower()*d.k*dot(a.n,d.n);
            const auto x=a.projection(n),y=d.projection(n);
            result-=v.color[k]*(2*prod/(x*y)-square(a.mass/x)-square(d.mass/y));
        }
        return b.c.alpha_s/pi*result;
    }

    // Sample logit(x) to cover both the soft edge and a nearly
    // collinear beam taking most of the energy. Use the mixture density
    // for all four charged directions and a uniform component. A random
    // translation for each host point includes the hard integral's
    // sampling variance in the host error, with no shared grid.
    template<class Matrix> R remainder(unsigned draws,std::uint64_t seed,Matrix real) const {
        if (!draws) throw std::invalid_argument("Missing resolved gluon draws");
        std::mt19937_64 rng(seed);
        const auto u=[&](){return (R(rng()>>12)+.5L)/4503599627370496.L;};
        const R Q=b.c.roots;
        const R end=1-std::max(c.collinear,square((b.p[2].mass+b.p[3].mass)/Q));
        const R start=std::log(c.soft/(1-c.soft)),length=std::log(end/(1-end))-start;
        R total=0;
        const R shift=u();
        const final_jets::transfer_map transfer(b,c,end);
        const R beam_shift=transfer.share?u():0;
        for (unsigned j=0;j<draws;++j) {
            const R t=std::fmod(shift+(j+.5L)/draws,1.L);
            const bool focus=t<transfer.share;
            R x,z;
            direction dir{};
            if (focus) {
                const R v=std::fmod(beam_shift+.75487766624669276005L*j,1.L);
                const R y=transfer.regulator*std::expm1(transfer.slope*v);
                x=transfer.energy_fraction(y,t/transfer.share);
                const R p=momentum(Q*std::sqrt(1-x),b.p[2].mass,b.p[3].mass);
                const R w=u(),phi=2*pi*u();
                if (!transfer.orient(x,y,p,w,phi,z,dir)) continue;
            } else {
                const R w=(t-transfer.share)/(1-transfer.share);
                x=1/(1+std::exp(-start-w*length));
                z=2*u()-1;
            }
            const R energy=x*Q/2;
            const born_point k(b.c,z);
            const R q=Q*std::sqrt(1-x),p=momentum(q,k.p[2].mass,k.p[3].mass);
            R reg[4]{},slope[4]{};
            unsigned axis[5]={0},count=1;
            for (unsigned i=0;i<4;++i) if (c.gluon[i] || c.quark[i]) {
                const R r=i<2?k.p[i].k:p;
                const R m=k.p[i].mass;
                reg[i]=c.gluon[i]?c.collinear/x:square(m)/(2*r*(std::hypot(r,m)+r));
                slope[i]=std::log1p(1/reg[i]);
                axis[count++]=i;
            }
            if (!focus) {
                const auto choice=unsigned(count*u()),i=axis[choice];
                const auto y=choice?reg[i]*std::expm1(slope[i]*u()):u();
                const auto phi=2*pi*u(),a=2*std::sqrt(y*(1-y))*std::cos(phi);
                const auto& n=k.p[i].n;
                dir={(1-2*y)*n[0]+a*n[2],2*std::sqrt(y*(1-y))*std::sin(phi),
                                    (1-2*y)*n[2]-a*n[0]};
            }
            R lab[5][4];
            const auto jac=k.recoil(energy,dir,lab);
            if (!final_jets::accepts(c,b.c,lab)) continue;
            R density=1;
            for (unsigned h=1;h<count;++h) {
                const unsigned l=axis[h];
                const auto& d=k.p[l].n;
                const R w=(square(d[0]-dir[0])+square(d[1]-dir[1])+square(d[2]-dir[2]))/4;
                density+=1/((reg[l]+w)*slope[l]);
            }
            const R matrix=real(lab);
            if (!(matrix>=0 && std::isfinite(matrix)))
                throw std::domain_error("Invalid hard radiation weight");
            // d logit(x) = dx / (x (1-x)); the energy measure is dx/x.
            const R ordinary=density/(count*length*x*(1-x));
            const R pdf=(1-transfer.share)*ordinary+
                        transfer.share*transfer.density(x,p,dir,lab);
            total+=matrix*jac*square(energy/(2*pi))/(pdf*x*c.cosine);
        }
        return total/draws+beam_convolution();
    }
};
} // namespace hepcat::sm_loop::massive_ir
