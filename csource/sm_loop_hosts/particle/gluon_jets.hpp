#pragma once

// Gluon-only jet coefficient at fixed incident energy. All six quarks in
// model 1 have nonzero masses. They contribute to the loop, but there is
// no unresolved massless quark splitting. The final state excludes massive
// quark pairs. The incoming gg coefficient is factorized in MSbar.
// See Harris and Owens, hep-ph/0102128, Eqs. (2.41), (2.51), (3.101)-(3.106).
#include "host_virtual.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <random>
#include <stdexcept>

namespace hepcat::sm_loop::gluon_jets {
using real=long double;
constexpr real pi=3.1415926535897932384626433832795L;
struct settings {
    real roots,cut,alpha_s,mu_r,mu_f;
    real soft=.001L,collinear=.000001L,radius=.4L;
    real second_jet_fraction=1;
    bool count_jets=false;
    // At Born level both jets have equal pT, also after the longitudinal
    // boost in the beam convolution. Count each jet or the dijet event.
    constexpr int born_weight() const { return count_jets?2:1; }
    void check() const {
        if (!(roots>0 && cut>0 && cut<1 && alpha_s>0 && mu_r>0 && mu_f>0 &&
              radius>0 && radius<=1 && soft>0 && soft<.1L &&
              collinear>0 && collinear<soft*.05L && soft<cut*cut &&
              second_jet_fraction>=.5L && second_jet_fraction<=1 &&
              (!count_jets || second_jet_fraction==1) &&
              std::isfinite(roots+mu_r+mu_f+alpha_s)))
            throw std::invalid_argument("Invalid gluon jet scales, cuts or slicing parameters");
        // Keep in sync with check_jet_resolution in sm_measurement.py.
        if (soft*soft>=1-cut*cut || collinear>=soft*(1-cut*cut)*radius*radius/4)
            throw std::invalid_argument("Slicing cutoffs too large for this jet resolution");
    }
};
struct estimate {real value,error;};
inline real sq(real x) {return x*x;}
inline real born(real alpha_s,real z) {
    const real t=(1-z)/2,u=(1+z)/2;
    return 4.5L*sq(4*pi*alpha_s)*(3-t*u+t/sq(u)+u/sq(t));
}
// Average of B(z) between -c and c. Use the same profile to distribute
// the integrated hard contribution in the total rate. Only the integral
// of this projected weight is meaningful.
inline real mean_born(const settings& s) {
    const real c=s.cut;
    return 4.5L*sq(4*pi*s.alpha_s)*(2.75L+c*c/12+8/(1-c*c)-4*std::atanh(c)/c);
}
inline real dilog(real x) {
    if (x==0) return 0;
    if (x==1) return pi*pi/6;
    if (x>.5L) return pi*pi/6-std::log(x)*std::log1p(-x)-dilog(1-x);
    real r=0;
    for (int i=64;i>=1;--i) r=x*(1.L/(i*i)+r);
    return r;
}

// Initial-state finite convolution, for one beam. Under the collinear
// boost pT is invariant. The reduced two-body flux gives 1/x. Keep the
// reduced scattering angle fixed. Integrate in log(1-x). Here s is the
// original partonic energy squared as in (2.71), before the splitting.
inline real beam(const settings& s,real z) {
    const real y=(sq(s.cut)-sq(z))/(1-sq(z));
    if (y<=s.soft) return 0;
    const auto f=[&](real l) {
        const auto u=std::exp(l),x=1-u;
        return 6*(1+sq(u/x)+u*u)*std::log(s.collinear*u*sq(s.roots/s.mu_f));
    };
    // Eight point Gauss-Legendre, with extra intervals at small x.
    constexpr real a[]={.18343464249564980494L,.52553240991632898582L,
                        .79666647741362673959L,.96028985649753623168L};
    constexpr real w[]={.36268378337836198297L,.31370664587788728734L,
                        .22238103445337447054L,.10122853629037625915L};
    real lower=std::log(s.soft),upper=std::log(y),sum=0;
    while (upper>lower) {
        const auto h=std::min({.5L,-upper/2,(upper-lower)/2});
        if (!(h>0)) throw std::runtime_error("Degenerate gluon jet beam integral");
        for (int j=0;j<4;++j)
            sum+=h*w[j]*(f(upper-h*(1+a[j]))+f(upper-h*(1-a[j])));
        upper-=2*h;
    }
    return sum;
}

struct unresolved {real ir2,ir,finite;};
inline unresolved counterterm(const settings& s,real z,const host_virtual& v) {
    s.check();
    if (!(std::abs(z)<=s.cut && v.born>0))
        throw std::invalid_argument("Expected an accepted two-body point");
    const real B=v.born,Ls=std::log(s.soft),Lc=std::log(s.collinear);
    const real L=2*std::log(s.mu_r/s.roots),Lf=2*std::log(s.roots/s.mu_f);
    const real t=(1-z)/2,u=(1+z)/2;
    // The eikonal color weight per unordered pair is -2 <B|Ti.Tj|B>.
    const real ct=-2*(v.color[1]+v.color[4]),cu=-2*(v.color[2]+v.color[3]);
    const auto angular=[&](real r) {
        return sq(std::log(r))/2+dilog(1-r)+2*Ls*std::log(r);
    };
    const real a2=12*B;
    const real soft1=-2*Ls*a2-ct*std::log(t)-cu*std::log(u);
    const real soft0=2*sq(Ls)*a2+ct*angular(t)+cu*angular(u);
    const real jet1=5.5L+6*Ls;
    const real jet0=3*(67.L/18-pi*pi/3-sq(Ls))-Lc*jet1;
    const real a1=soft1+4*B*jet1;
    const real a0=soft0+2*B*(jet0+Lf*jet1+beam(s,z));
    // Convert the common Gamma(1-e)/Gamma(1-2e) in the slicing
    // integrals to the CutTools Laurent convention of the virtual.
    const real norm=s.alpha_s/(2*pi);
    return {norm*a2,norm*(a1+L*a2),
            norm*(a0+L*a1+(L*L/2-pi*pi/6)*a2)};
}

inline host_virtual correlated_born(real alpha_s,real z) {
    host_virtual v;
    v.born=born(alpha_s,z);
    const auto t=(1-z)/2,u=(1+z)/2,n=-1.5L*v.born/(1+t*t+u*u);
    const auto c12=n*(t*t+u*u),c13=n*(1+u*u),c14=n*(1+t*t);
    v.color={c12,c13,c14,c14,c13,c12};
    return v;
}

// The hard integral is projected onto the normalized Born distribution.
// Apply the same projection to the counterterm, keeping the complete
// interference differential. The counterterm's collinear convolution
// ends at c_*^2=(c^2-d_s)/(1-d_s). Resolve its endpoint logarithm by
// integrating in log(c-z), and integrate the remaining interval directly.
inline real mean_counterterm(const settings& s,unsigned n=32) {
    s.check();
    const auto value=[&](real z){
        return counterterm(s,z,correlated_born(s.alpha_s,z)).finite;
    };
    const real c=s.cut, end=std::sqrt((c*c-s.soft)/(1-s.soft));
    const real length=std::log(c/(c-end));
    constexpr real a[]={.18343464249564980494L,.52553240991632898582L,
                        .79666647741362673959L,.96028985649753623168L};
    constexpr real w[]={.36268378337836198297L,.31370664587788728734L,
                        .22238103445337447054L,.10122853629037625915L};
    real answer=0;
    for (unsigned j=0;j<n;++j) for (int i=0;i<4;++i) for (int sign:{-1,1}) {
        const real x=(2*j+1+sign*a[i])/(2*n),q=c*std::exp(-x*length);
        answer+=w[i]*(length*q*value(c-q)+(c-end)*value(end+(c-end)*x))/(2*n*c);
    }
    return answer;
}

inline real inclusive(const settings& s,real z,const host_virtual& v,real hard_value) {
    const auto c=counterterm(s,z,v);
    if (!(std::abs(v.qcd_double+c.ir2)+std::abs(v.qcd_single+c.ir)<1.e-8L*v.born &&
          std::abs(v.born-born(s.alpha_s,z))<1.e-8L*v.born))
        throw std::domain_error("Gluon Born normalization or infrared cancellation failed");
    struct cache {
        std::array<real,7> key{};
        real value=0;
    };
    static thread_local cache last;
    const std::array<real,7> key{s.roots,s.cut,s.alpha_s,s.mu_r,s.mu_f,s.soft,s.collinear};
    if (last.key!=key) {
        const auto avg=mean_counterterm(s);
        if (!(std::abs(avg-mean_counterterm(s,64))<1.e-8L*mean_born(s)))
            throw std::domain_error("Gluon jet counterterm quadrature failed to converge");
        last={key,avg};
    }
    // The resolved integral already counts jets. All two-body terms
    // (including both factorization remnants) share the Born weight.
    const auto n=s.born_weight();
    return v.born*(n+(hard_value+n*last.value)/mean_born(s))+n*v.qcd_finite;
}

inline real error_pb(const settings& s,const estimate& e) {
    // Same GeV^-2 to pb convention as the independent jet survey.
    return e.error*s.cut*389379338.L/(32*pi*sq(s.roots));
}

using momentum=std::array<real,4>;
using event=std::array<momentum,5>;
using invariants=std::array<std::array<real,5>,5>;

// All momenta are future pointing, in units of half the beam pair
// energy. x is the energy fraction of leg 5. y and u are (1-cos)/2
// relative to beam 1 in the CM and leg 3 in the 34 rest frame.
inline event momenta(real x,real y,real u,real phi) {
    const real a=1-2*y,b=2*std::sqrt(y*(1-y));
    const real t=2*std::sqrt((1-x)*u*(1-u)),l=1-x-(2-x)*u;
    const real c=t*std::cos(phi),d=t*std::sin(phi);
    return {{{1,0,0,1},{1,0,0,-1},
             {1-x+x*u,l*b+c*a,d,l*a-c*b},
             {1-x*u,-(x+l)*b-c*a,-d,-(x+l)*a+c*b},
             {x,x*b,0,x*a}}};
}
inline invariants pairs(const event& p,real x,real y,real u) {
    invariants m{};
    m[0][1]=1;
    for (int i:{2,3}) {
        m[0][i]=(p[i][0]-p[i][3])/2;
        m[1][i]=(p[i][0]+p[i][3])/2;
    }
    m[0][4]=x*y; m[1][4]=x*(1-y);
    m[2][4]=x*u; m[3][4]=x*(1-u); m[2][3]=1-x;
    for (int i=0;i<5;++i) for (int j=0;j<i;++j) m[i][j]=m[j][i];
    return m;
}

// Color sum of the two conjugate five-gluon Parke-Taylor amplitudes.
// Each of the twelve unoriented cyclic orders enters once. Input
// m_ij=|s_ij|/s. Returns s times the averaged matrix element squared,
// prior to the 1/3! for three identical gluons.
inline real five_gluons(real alpha_s,const invariants& m) {
    real numerator=0,denominators=0;
    for (int i=0;i<5;++i)
        for (int j=0;j<i;++j) numerator+=sq(sq(m[i][j]));
    for (int a=1;a<=4;++a) for (int d=a+1;d<=4;++d) {
        int b=1;
        while (b==a || b==d) ++b;
        const int c=10-a-b-d;
        denominators+=(1/(m[a][b]*m[c][d])+1/(m[a][c]*m[b][d]))/
            (m[0][a]*m[0][d]*m[b][c]);
    }
    const real g2=4*pi*alpha_s;
    return (27.L/8)*g2*g2*g2*numerator*denominators;
}

inline real pt2(const momentum& p) {return sq(p[1])+sq(p[2]);}
inline bool merge(const settings& s,const momentum& a,const momentum& k) {
    const real product=pt2(a)*pt2(k);
    if (product==0) return false;
    const real cosine=(a[1]*k[1]+a[2]*k[2])/std::sqrt(product);
    if (cosine<=std::cos(s.radius)) return false;
    const auto dy=std::atanh(a[3]/a[0])-std::atanh(k[3]/k[0]);
    return sq(dy)+sq(std::acos(std::min(1.L,cosine)))<sq(s.radius);
}

// With three massless daughters and R<=1, a pair closer than R has
// positive transverse dot product. The opposing gluon has greater pT
// than either, so only the two softer daughters can merge. Four-momentum
// addition gives the merged jet the pT of the leading gluon.
inline int jet_weight(const settings& s,const event& p) {
    const real threshold=1-sq(s.cut);
    int i=2,j=3,k=4;
    if (pt2(p[i])<pt2(p[j])) std::swap(i,j);
    if (pt2(p[j])<pt2(p[k])) std::swap(j,k);
    if (pt2(p[i])<pt2(p[j])) std::swap(i,j);
    if (pt2(p[i])<=threshold) return 0;
    if (!s.count_jets && pt2(p[j])>threshold*sq(s.second_jet_fraction)) return 1;
    if (merge(s,p[j],p[k])) return s.born_weight();
    return s.count_jets ? 1+(pt2(p[j])>threshold)+(pt2(p[k])>threshold) : 0;
}

// Preserve the dijet predicate for callers that need the event selection
// independently of the inclusive counting convention.
inline bool two_jets(settings s,const event& p) {
    s.count_jets=false;
    return jet_weight(s,p)!=0;
}

// Hard non-collinear phase space. The smallest-pT gluon is assigned
// label 5, so there are three equivalent sectors. Beam exchange and
// 3<->4 allow both y and u to be folded. The reduced rate is normalized
// for the hosts' two-body measure and their identical-particle factor.
template<class Matrix>
inline real hard_point(const settings& s,const std::array<real,4>& r,const Matrix& matrix) {
    const real lx=std::log((1-s.collinear)/s.soft);
    const real x=s.soft*std::exp(lx*r[0]),ly=std::log(x/(2*s.collinear));
    const real y=.5L*std::exp(-ly*r[1]),u=.5L*std::exp(-ly*r[2]);
    const auto p=momenta(x,y,u,2*pi*r[3]);
    if (pt2(p[4])>std::min(pt2(p[2]),pt2(p[3])) ||
        std::min(p[2][0],p[3][0])<s.soft) return 0;
    const auto weight=jet_weight(s,p);
    if (!weight) return 0;
    const auto m=pairs(p,x,y,u);
    if (std::min({m[0][2],m[1][2],m[0][3],m[1][3]})<s.collinear) return 0;
    return weight*lx*sq(ly*x)*y*u*matrix(s,p,m)/(4*pi*pi*s.cut);
}

// Independent random translations of a four-dimensional Halton rule.
// The uncertainty is the standard error across translations. It is not
// the separate finite-cutoff bias, which needs a slicing scan.
template<class Matrix>
inline estimate sample(const settings& s,unsigned draws,unsigned seed,const Matrix& matrix) {
    s.check();
    constexpr unsigned blocks=16;
    if (draws<blocks || draws%blocks) throw std::invalid_argument("Use a multiple of 16 jet samples");
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<real> uniform;
    constexpr unsigned base[]={2,3,5,7};
    real mean=0,var=0;
    for (unsigned j=0;j<blocks;++j) {
        std::array<real,4> shift{};
        for (auto& d:shift) d=uniform(rng);
        real sum=0;
        for (unsigned i=1;i<=draws/blocks;++i) {
            auto r=shift;
            for (int k=0;k<4;++k) {
                const auto b=base[k];
                real power=1;
                for (unsigned n=i;n;n/=b) {
                    power/=b;
                    r[k]+=(n%b)*power;
                }
                if (r[k]>=1) --r[k];
            }
            sum+=hard_point(s,r,matrix);
        }
        const auto y=sum/(draws/blocks)-mean;
        mean+=y/(j+1);
        var+=sq(y)*j/(j+1);
    }
    return {mean,std::sqrt(var/(blocks*(blocks-1)))};
}

inline estimate hard(const settings& s,unsigned draws=1048576,unsigned seed=37281) {
    return sample(s,draws,seed,[](const settings& c,const event&,const invariants& m) {
        return five_gluons(c.alpha_s,m);
    });
}
} // namespace hepcat::sm_loop::gluon_jets
