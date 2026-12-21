#pragma once
#include "sm_ww_closed.hpp"
#include "sm_pair_photon_algebra.hpp"
#include "sm_pair_virtual_spin.hpp"
#include "loop_sewing.hpp"
#include <cmath>

namespace hepcat::sm_loop::ww_detail {
using pair_detail::dyad;
inline unsigned index(ww_spins h) {
    unsigned j=0;
    for (int i:{0,1}) {
        if (h[i]!=-1 && h[i]!=1) throw std::invalid_argument("Use +/-1 for fermions");
        j=2*j+(h[i]>0);
    }
    for (int i:{2,3}) {
        if (h[i]!=-2 && h[i]!=0 && h[i]!=2) throw std::invalid_argument("Use -2,0,+2 for W helicities");
        j=3*j+1+h[i]/2;
    }
    return j;
}

// Order the fermion links along the particle flow. A cycle starting
// on an antiparticle has its two charged ends in the opposite order.
template<class T> struct path {
    bool reverse,scalar;
    T m,n,left,right; // m repeated, weights include color and both charged couplings
    int neutral;     // 0 photon, 1 Z, 2 Higgs
};
template<class T> struct input {
    T mass,mw,mz,mh,root2,e,gz,gw2,ha,hww,charge,left,right;
    std::vector<path<T>> paths;
};
template<class T,class Get>
input<T> tree_inputs(const model& sm,const std::string& beam,Algebra& a,Get get) {
    symbolic::inputs d(sm,a);
    const auto& f=sm.particle(beam);
    if (f.name!=beam || f.spin2!=1 || f.color!=1 || f.mass=="0")
        throw std::invalid_argument("Expected a charged lepton beam");
    const auto z=d.coupling(f,f,"Z");
    const auto photon=d.coupling(f,f,"A.+");
    const auto yuk=d.coupling(f,f,"h");
    if (photon.first!=photon.second || yuk.first!=yuk.second)
        throw std::invalid_argument("Expected a vector charge and scalar Yukawa coupling");
    return {get(d.mass(beam)),get(d.mass("W+")),get(d.mass("Z")),get(d.mass("h")),
        get(a.call("Power",{a.integer(2),a.exact(mpq_class(1,2))})),
        get(d.vector_triplet("A.+")),get(d.vector_triplet("Z")),0,
        get(yuk.first),get(d.vector_higgs("W+")),get(photon.first),get(z.first),get(z.second),{}};
}
template<class T,class Get>
input<T> inputs(const model& sm,const std::string& beam,Algebra& a,Get get) {
    auto out=tree_inputs<T>(sm,beam,a,get);
    symbolic::inputs d(sm,a);
    const auto pi=get(a.atom("Pi"));
    const auto unit=1/(16*pi*pi);
    loop_sewing::planner plan(sm);
    loop_sewing::options opt;
    opt.proper_only=true;
    unsigned partners=0;
    for (const auto& neutral:{"A.+","Z","h"}) {
        const int which=std::string(neutral)=="A.+"?0:std::string(neutral)=="Z"?1:2;
        plan.for_each_cycle({neutral,"W+","W-"},[&](const auto& c) {
            if (!c.closed_fermion) return true;
            const auto& b=c.corners;
            if (b.size()!=3 || b[0].next!=b[2].next || b[1].shift!=3)
                throw std::invalid_argument("Expected a diagonal neutral end on a charged cycle");
            const auto& x=sm.particle(b[0].next);
            const auto& y=sm.particle(b[1].next);
            const bool reverse=x.name!=b[0].next;
            const auto g=d.coupling(x,x,neutral);
            const auto u=d.coupling(x,y,reverse?"W-":"W+");
            const auto v=d.coupling(y,x,reverse?"W+":"W-");
            if (x.color!=y.color || u.second!=a.integer(0) || v.second!=a.integer(0))
                throw std::invalid_argument("Expected color singlet, left-handed charged ends");
            const T charged=get(u.first)*get(v.first);
            if (which==1 && x.name==beam) {
                if (y.mass!="0") throw std::invalid_argument("Expected a massless neutral partner");
                out.gw2=charged;
                ++partners;
            }
            const T factor=unit*charged*get(a.exact(mpq_class(x.color,c.symmetry_divisor)));
            out.paths.push_back({reverse,which==2,get(d.mass(x.name)),get(d.mass(y.name)),
                                 factor*get(g.first),factor*get(g.second),which});
            return true;
        },opt);
    }
    if (partners!=1) throw std::invalid_argument("Expected one diagonal neutrino partner");
    return out;
}

template<class T> struct point {
    using mat=dyad<T>;
    T s,scalar,photon,z,nu,higgs,born;
    mat Q,R,K,X,Y,electric,Z,J,dual_z;
    mat photon_link() const {return (1/s)*electric;}
    static T dot(mat a,mat b) {return (a.a*b.d+a.d*b.a-a.b*b.c-a.c*b.b)/2;}
    point(const input<T>& d,T transfer,T cosine,ww_spins h):s(transfer) {
        using std::sqrt;
        index(h);
        const T E=sqrt(s)/2,m=d.mw,k=sqrt(s/4-m*m),f=d.mass;
        const T c=cosine,r=sqrt((1-c)*(1+c));
        K={2*E,0,0,2*E};
        Q={E+k*c,k*r,k*r,E-k*c};
        R=K-Q;
        // The two transverse spin states and the symmetric longitudinal
        // product, in the scattering plane. X and Y are outgoing.
        const int x=h[2]/2,y=h[3]/2;
        X=x?(1/d.root2)*mat{-r,c-x,c+x,r}:(1/m)*mat{k+E*c,E*r,E*r,k-E*c};
        Y=y?(1/d.root2)*mat{r,-c-y,-c+y,-r}:(1/m)*mat{k-E*c,-E*r,-E*r,k+E*c};
        two_mass_parameters<T> params{};
        params.s=s;params.beam_mass=f;params.m=m;
        const pair_detail::virtual_spin<T> states(params,c,{h[0],h[1],1,-1});
        const auto& line=states.initial;
        auto source=[&](T l,T u) {
            auto value=[&](mat B){return l*line.sandwich(0,0,B)+u*line.sandwich(1,1,B.adj());};
            return 2*mat{value({0,0,0,1}),-value({0,0,1,0}),
                         -value({0,1,0,0}),value({1,0,0,0})};
        };
        J=dot(X,Y)*(Q-R)+2*dot(R,X)*Y-2*dot(Q,Y)*X;
        const T z2=d.mz*d.mz;
        electric=source(d.charge,d.charge);
        Z=source(d.left,d.right);
        photon=d.e*dot(electric,J)/s;
        z=d.gz*dot(Z,J)/(s-z2);
        // Keep the divergence of the incident weak product at the
        // triangle. Only the elementary W pair has K.J identically zero.
        dual_z=(1/(s-z2))*Z;
        Z=(1/(s-z2))*(Z-(dot(Z,K)/z2)*K);
        const mat t=states.p-Q;
        nu=-d.gw2*line.sandwich(0,0,Y*t.adj()*X)/dot(t,t);
        scalar=d.ha*line.scalar(false)/(s-d.mh*d.mh);
        higgs=scalar*d.hww*dot(X,Y);
        born=photon+z+nu+higgs;
    }

    // The field shifts on an internal neutral end cancel between
    // its two ends and the two-point product. ZWW and the incident
    // Z end contain opposite powers of the cosine of the weak angle.
    template<class V>
    V dress(const input<T>& d,V de,V ds,V external,V aa_h,V az_h,V zz,V hh,bool neutral_only=false) const {
        const T z2=d.mz*d.mz;
        // The two photon insertions enter through H, since T=s*H.
        // Use the original spinor contraction for the mixed term.
        const T mixed_a=d.gz*dot(electric,J)/(s-z2);
        const T mixed_z=z*(d.e/d.gz);
        const T weak=z+higgs+(neutral_only?T{}:nu);
        return external*(photon+weak)+2*de*photon+2*(de-ds)*weak
            -2*(d.e/d.gz)*ds*mixed_a-aa_h*photon-az_h*(mixed_a+mixed_z)
            -zz*z/(s-z2)-hh*higgs/(s-d.mh*d.mh);
    }
};

photon_detail::scalar symbolic_shifts(Algebra&,const model&,const input<photon_detail::scalar>&,
                                     const point<photon_detail::scalar>&);

// Moment indices 0,1,2 stand for a constant and the two independent
// shifts. A pair of -1s represents a contracted pair of loop entries.
// Store the cubic coefficients symmetrically.
template<class V> struct moments {
    V zero,one[2],two[2][2],three[4],metric,metric_one[2];
};

// The charged ends select a single chirality. Along the flow, use
// k+K, k+B, k. A right-handed neutral end replaces two links by m.
// The scalar end has one replacement on either adjacent link.
template<class T,class V>
V join(const point<T>& p,const path<T>& f,const moments<V>& c) {
    using mat=dyad<T>;
    auto tr=[](mat x){return x.a+x.d;};
    const mat X=f.reverse?p.Y:p.X,Y=f.reverse?p.X:p.Y;
    const mat basis[]{f.reverse?p.Q:p.R,p.K};
    const mat J=f.neutral==0?p.photon_link():p.Z;
    const auto scalar=[&](mat u,mat v){return tr(Y*u.adj()*X*v.adj());};
    const auto left=[&](mat u,mat v,mat w){return tr(Y*u.adj()*X*v.adj()*J*w.adj());};
    V value{};
    for (int i=0;i<2;++i) {
        const auto u=basis[i];
        const auto first=c.one[i]+(i==0?c.zero:V{});
        if (!f.scalar)
            value=value+first*(f.m*f.m*f.right*tr(Y*u.adj()*X*J.adj()));
        for (int j=0;j<2;++j) {
            const auto v=basis[j];
            const auto second=c.two[i][j]+(i==0?c.one[j]:V{});
            if (f.scalar) {
                value=value+(2*second+(j==1?first:V{}))*(f.m*f.left*p.scalar*scalar(u,v));
                continue;
            }
            for (int l=0;l<2;++l) {
                const auto third=c.three[i+j+l]+(i==0?c.two[j][l]:V{})
                                +(j==1?c.two[i][l]:V{})+(i==0 && j==1?c.one[l]:V{});
                value=value+third*(f.left*left(u,v,basis[l]));
            }
        }
        if (f.scalar) continue;
        // One free shift remains in each placement of a metric.
        auto close=[&](auto fn){return pair_detail::trace<T>(fn)*f.left;};
        const T a=close([&](mat x,mat y){return left(u,x,y);});
        const T b=close([&](mat x,mat y){return left(x,u,y);});
        const T d=close([&](mat x,mat y){return left(x,y,u);});
        value=value+c.metric_one[i]*(a+b+d)+c.metric*(i==0?a:b);
    }
    if (f.scalar)
        value=value+c.metric*(2*f.m*f.left*p.scalar*pair_detail::trace<T>(scalar));
    // The closed matter sign cancels the vector sewing sign. A
    // scalar joins equal ends and keeps the closed matter sign.
    return f.scalar?-value:value;
}
} // namespace hepcat::sm_loop::ww_detail
