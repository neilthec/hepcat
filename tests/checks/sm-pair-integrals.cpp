// Contractions test the independent entries of a rank-two integral
// without using any amplitude. All identities are checked as Laurent series.
#include "sm_pair_integrals.hpp"
#include "sm_four_integral.hpp"
#include "loop_integral.hpp"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <vector>

namespace {
using namespace hepcat::sm_loop;
using R=long double;
using C=std::complex<R>;
using L=pair_laurent;
using list=std::vector<R>;
R worst=0;
unsigned checks=0;

L operator+(L a,L b) {
    return {a.uv+b.uv,a.double_pole+b.double_pole,a.ir+b.ir,a.finite+b.finite};
}
L operator*(R x,L a) {
    return {x*a.uv,x*a.double_pole,x*a.ir,x*a.finite};
}
L operator-(L a,L b) { return a+(-1)*b; }

// Multiplying the metric by D must retain the rational remnant.
L dimension(L x) {
    return 4*x-L{0,0,2.L*x.double_pole,2.L*(x.uv+x.ir)};
}
void compare(const char* test,L a,L b,R typical) {
    for (auto part:{&L::uv,&L::double_pole,&L::ir,&L::finite}) {
        const R scale=std::max({typical,std::abs(a.*part),std::abs(b.*part)});
        const R error=scale==0 && a.*part==b.*part ? 0 : std::abs(a.*part-b.*part)/scale;
        if (!(error<3.e-9L)) {
            std::cerr<<test<<" got "<<a.*part<<" expected "<<b.*part
                     <<" scaled difference "<<error<<'\n';
            throw std::runtime_error("Inconsistent tensor coefficient");
        }
        worst=std::max(worst,error);
        ++checks;
    }
}

void contractions(list s,list m,R mu) {
    const unsigned n=m.size();
    const auto f=pair_integrals(s,m,mu);
    // d[i][j] is (p_i-p_j)^2 in the original routing.
    R d[4][4]{};
    for (unsigned i=0;i<n;++i) d[i][(i+1)%n]=d[(i+1)%n][i]=s[i];
    if (n==4) {
        d[0][2]=d[2][0]=s[4];
        d[1][3]=d[3][1]=s[5];
    }
    // Cancel each denominator and restore the original loop variable
    // after translating the first surviving chord to zero.
    L cut[4]{},linear[4][4]{};
    for (unsigned i=0;i<n;++i) {
        std::vector<unsigned> keep;
        list masses,invariants;
        for (unsigned j=0;j<n;++j) if (i!=j) {
            keep.push_back(j);
            masses.push_back(m[j]);
        }
        invariants.push_back(d[keep[0]][keep[1]]);
        if (n==4) {
            invariants.push_back(d[keep[1]][keep[2]]);
            invariants.push_back(d[keep[2]][keep[0]]);
        }
        auto g=pair_integrals(invariants,masses,mu);
        cut[i]=g.scalar;
        linear[i][keep[0]]=(-1)*g.scalar;
        for (unsigned j=1;j<keep.size();++j) {
            linear[i][keep[j]]=g.vector[j-1];
            linear[i][keep[0]]=linear[i][keep[0]]-g.vector[j-1];
        }
    }
    L trace=dimension(f.metric);
    const R scale=n==3?1.L:1.e-5L;
    for (unsigned i=1;i<n;++i) {
        const R shift=m[i]-m[0]-d[i][0];
        L v{};
        L t[4]{};
        t[i]=2*f.metric;
        for (unsigned j=1;j<n;++j) {
            const R twice=d[i][0]+d[j][0]-d[i][j];
            v=v+twice*f.vector[j-1];
            trace=trace+(twice/2)*f.tensor[j-1][i-1];
            for (unsigned k=1;k<n;++k)
                t[k]=t[k]+twice*f.tensor[j-1][k-1];
        }
        // 2 (k,p_i) = d_i - d_0 + m_i^2 - m_0^2 - p_i^2.
        compare("vector",v,cut[i]-cut[0]+shift*f.scalar,scale);
        for (unsigned k=1;k<n;++k)
            compare("tensor",t[k],linear[i][k]-linear[0][k]+shift*f.vector[k-1],scale);
    }
    compare("trace",trace,cut[0]+m[0]*f.scalar,scale);
}

// Contract the cubic triangle with the first shift. The identity
// 2 k.p1 = D1-D0 + m1^2-m0^2-p1^2 leaves two translated rank-two
// bubbles and the rank-two triangle. This tests all six new moments.
void cubic(list s,list m,R mu) {
    const auto c=pair_integrals(s,m,mu,true);
    const auto b=pair_integrals({s[2]},{m[0],m[2]},mu);
    const auto d=pair_integrals({s[1]},{m[1],m[2]},mu);
    const R a=s[0],p=(s[0]+s[2]-s[1])/2,u=m[1]-m[0]-a;
    const auto x=c.metric_vector[0],y=c.metric_vector[1];
    compare("C00i",2*(a*x+p*y),b.metric-d.metric+u*c.metric,std::abs(a));
    compare("C111",2*(a*c.cubic[0]+p*c.cubic[1]+2*x),
            u*c.tensor[0][0]-d.tensor[0][0]-2*d.vector[0]-d.scalar,1);
    compare("C112",2*(a*c.cubic[1]+p*c.cubic[2]+y),
            u*c.tensor[0][1]+d.tensor[0][0]+d.vector[0],1);
    compare("C122",2*(a*c.cubic[2]+p*c.cubic[3]),
            u*c.tensor[1][1]+b.tensor[0][0]-d.tensor[0][0],1);
}

// Separate tensor coefficients from COLLIER versus the direct null
// integrals. Approach s+d=0 from the physical side in both crossings.
// Integrate over an undeformed simplex for spacelike data. No reduction,
// tensor provider, angular limit or divided differences in this check.
void collinear_moments() {
    const auto nodes=hepcat::loop_sewing::integral::unit_rule(16);
    const R m=4,mu=3;
    for (list s:{list{0,0,0,-2,-5,0},list{0,0,0,-2,-.0007L,-5},
                 list{0,0,0,-7,-3,-4},list{0,-7.0004L,0,0,-4,-3},
                 list{-1,0,0,0,0,-3},list{0,0,0,0,0,0}}) {
        const auto box=tensor_moments(s,list(4,m),mu,4);
        const auto low=pair_integrals(s,list(4,m),mu);
        compare("collinear D",box.at({}),low.scalar,1/(m*m));
        compare("collinear D00",box.at({1}),low.metric,1/m);
        for (unsigned g=0;g<=2;++g) for (unsigned a=0;a+2*g<=4;++a)
        for (unsigned b=0;a+b+2*g<=4;++b) for (unsigned c=0;a+b+c+2*g<=4;++c) {
            R sum=0;
            for (auto [u,x]:nodes) for (auto [v,y]:nodes) for (auto [w,z]:nodes) {
                const R p=u,q=(1-u)*v,r=(1-u)*(1-v)*w,t=(1-u)*(1-v)*(1-w);
                const R d=m-p*q*s[0]-q*r*s[1]-r*t*s[2]-t*p*s[3]-p*r*s[4]-q*t*s[5];
                const R f=g==0?1/(d*d):g==1?-1/(2*d):std::log(mu*mu/d)/4;
                sum+=x*y*z*(1-u)*(1-u)*(1-v)*f*std::pow(-q,int(a))*
                         std::pow(-r,int(b))*std::pow(-t,int(c));
            }
            const auto value=box.at({g,a,b,c});
            if (std::abs(value.finite-sum)>5.e-12L*std::abs(sum)) {
                std::cerr<<"D "<<g<<" "<<a<<b<<c<<" "<<s[4]<<" "<<s[5]
                         <<" "<<s[3]<<" got "<<value.finite<<" direct "<<sum
                         <<" diff "<<std::abs(value.finite-sum)<<'\n';
                throw std::runtime_error("Independent collinear quadrature disagrees");
            }
            compare("collinear D moments",value,{g==2?1.L/24:0,0,0,sum},std::abs(sum));
        }
    }
}

void null_moments() {
    const R mu=91;
    for (auto [u,v,b]:std::vector<std::array<R,3>>{{8100,8100,0},{6400,6400,30000},
                                                     {0,8100,0},{0,0,0}}) {
        for (R s:{40000.L,-40000.L}) {
            const auto tri=pair_integrals({0,s,0},{b,u,v},mu);
            compare("null C00",tri.metric,{.25L,0,0,null_triangle_metric(s,b,u,v,mu)},1);
            for (R d:{s>0?-14000.L:15000.L,-s+.001L}) {
                const auto box=pair_integrals({0,0,0,0,s,d},{u,0,v,b},mu);
                const auto weighted=d*(box.scalar+box.vector[0]+box.vector[2]+box.tensor[0][2])
                                    -2*box.metric;
                const auto x=null_mixed_box(s,d,u,v,b,mu);
                compare("mixed D",weighted,{0,x[0],x[1],x[2]},1/std::abs(s));
            }
        }
    }
}

void bubble() {
    const R mu=91.188L,s=250000,a=29929,b=6467;
    auto x=pair_integrals({s},{a,b},mu);
    auto tad=[&](R m){return L{m,0,0,m*(1+std::log(mu*mu/m))};};
    compare("B1",2*s*x.vector[0],tad(a)-tad(b)+(b-a-s)*x.scalar,s);
    compare("B11",dimension(x.metric)+s*x.tensor[0][0],tad(b)+a*x.scalar,s);
    compare("scaleless bubble",pair_integrals({0},{0,0},mu).scalar,{1,0,-1,0},1);
}

void reject() {
    auto bad=[](list s,list m,R scale) {
        try {pair_integrals(s,m,scale);}
        catch(const std::invalid_argument&) {return;}
        throw std::runtime_error("Invalid integral accepted");
    };
    bad({}, {0},1);
    bad({1},{0,0,0},1);
    bad({1},{1,-1},1);
    bad({std::numeric_limits<R>::infinity()},{1,1},1);
    bad({1},{1,1},0);
}
} // namespace

int main() try {
    collinear_moments();
    reject();
    bubble();
    null_moments();
    const R h=173.L*173,w=80.419L*80.419L,z=91.188L*91.188L;
    for (R mu:{91.188L,182.376L}) {
        // The two external chords can be independent even with zero Gram.
        // Check every choice of the coincident-invariant pair, both the
        // soft endpoint and the open and closed cuts.
        for (auto [a,b]:{std::pair<R,R>{w,0},{25,4},{w,z},{h,9},{9,h},{9,0}}) {
            list s{0,w,w},m{a,a,b};
            for (int j=0;j<3;++j) {
                contractions(s,m,mu);
                cubic(s,m,mu);
                std::rotate(s.begin(),s.begin()+1,s.end());
                std::rotate(m.begin(),m.begin()+1,m.end());
            }
        }
        // s far smaller than both equal internal masses. There is
        // no usable forward recurrence in 1/s in this limit.
        const auto heavy=tensor_moments({0,1.e-11L,1.e-11L},{w,w,w},mu,7);
        compare("heavy seventh chord",heavy.at({0,7,0,0}),{0,0,0,1/(72*w)},1/w);
        compare("heavy third metric",heavy.at({3,0,1,0}),
                {-w*w/96,0,0,-w*w/96*(std::log(mu*mu/w)+1.5L)},w*w/96);
        // Check the highest chord and trace independently. For the box,
        // the pole of four metric pairs is the integral of F^2/32 over
        // the unit simplex, F=w-s x0 x2-t x1 x3.
        const auto eighth=tensor_moments({0,1.e-11L,1.e-11L},{w,w,w},mu,8);
        compare("heavy eighth chord",eighth.at({0,8,0,0}),{0,0,0,-1/(90*w)},1/w);
        for (R s:{-5000.L,90000.L}) {
            const R t=-8000.L;
            const auto box=tensor_moments({0,0,0,0,s,t},{w,w,w,w},mu,8);
            const auto p=box.at({4,0,0,0});
            const R pole=(w*w/6-w*(s+t)/60+(4*(s*s+t*t)+2*s*t)/5040)/32;
            compare("four metric pairs",{p.uv,p.double_pole,p.ir,0},{pole,0,0,0},pole);
        }
        const auto soft=tensor_moments({0,w,w},{w,w,0},mu,7);
        compare("soft triangle",soft.at({0,0,0,0}),
                {0,0,1/(2*w),std::log(mu*mu/w)/(2*w)},1/w);
        compare("soft seventh chord",soft.at({0,7,0,0}),
                {0,0,0,1/(56*w)},1/w);
        compare("soft seventh spectator",soft.at({0,0,7,0}),
                {0,0,-1/(2*w),-(std::log(mu*mu/w)/2+363.L/140)/w},1/w);
        cubic({-12000,-8000,-9000},{w,z,h},mu);
        cubic({w,w,250000},{h,25,h},mu);
        cubic({w,w,562500},{0,1,0},mu);
        contractions({0,0,250000},{0,0,0},mu);
        contractions({h,250000,h},{0,h,h},mu);
        contractions({h,250000,h},{w,0,0},mu);
        for (R t:{-52000.L,-149000.L}) {
            for (R v:{0.L,w}) {
                const auto ref=soft_massless_box(250000,t,v,mu);
                auto x=pair_integrals({0,0,0,0,250000,t},{0,0,v,0},mu);
                compare("soft integral",x.scalar,{0,ref[0],ref[1],ref[2]},1.e-10L);
                contractions({0,0,0,0,250000,t},{0,0,v,0},mu);
                contractions({0,0,h,h,250000,t},{0,0,v,h},mu);
            }
            contractions({0,0,h,h,250000,t},{w,0,w,0},mu);
            contractions({0,0,h,h,250000,t},{z,0,z,h},mu);
            // Both opposite massive links on the open cut. Include
            // unequal exchanged masses and a nonzero incident mass.
            contractions({9,9,h,h,250000,t},{w,9,z,h},mu);
            contractions({9,9,9,9,250000,t},{z,9,z,9},mu);
            auto box=pair_integrals({0,0,0,0,250000,t},{w,0,w,h},mu);
            compare("finite integral",box.scalar,{0,0,0,finite_massless_box(250000,t,w,w,h)},1.e-10L);
        }
    }
    std::cout<<checks<<" Laurent components checked, largest scaled difference "<<worst<<'\n';
} catch(const std::exception& e) {
    std::cerr<<e.what()<<'\n';
    return 1;
}
