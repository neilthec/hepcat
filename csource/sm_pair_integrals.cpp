#include "sm_pair_integrals.hpp"
#include "collier_lock.hpp"

#include <algorithm>
#include <optional>
#include <cmath>
#include <stdexcept>
#include <string>

extern "C" void hepcat_pair_init();
extern "C" int hepcat_pair_tensor(int,int,const long double*,const long double*,
                                  long double,long double*,int);

namespace hepcat::sm_loop {
namespace pair_detail {
void pair_absorptive_cut(pair_tensor&,const std::vector<long double>&,
                         const std::vector<long double>&);
}

static void check_integral(const std::vector<long double>& s,
                           const std::vector<long double>& m2,long double mu) {
    const auto n=m2.size();
    if (n<2 || n>4 || s.size()!=n*(n-1)/2)
        throw std::invalid_argument("Expected bubble, triangle or box invariants and masses");
    if (!(mu>0 && mu*mu>0 && std::isfinite(mu*mu)))
        throw std::invalid_argument("Expected a finite positive scale");
    for (auto m:m2)
        if (!std::isfinite(m) || m<0)
            throw std::invalid_argument("Expected nonnegative finite squared masses");
    for (auto x:s)
        if (!std::isfinite(x)) throw std::invalid_argument("Expected finite pair invariants");

}

// Static tensor coefficients without inversion of a Gram matrix.
// Two neighboring links have the same nonzero mass and a null difference.
// Their parameter sum t leaves a beta integral in their partition. Keep
// the two chord labels separate even though the transfer has square zero.
namespace {
using real=long double;
using complex=std::complex<real>;
real harmonic(unsigned n) {
    real z=0;
    for (;n;--n) z+=1.L/n;
    return z;
}
real beta(unsigned i,unsigned j) {
    real x=1.L/(1+j);
    for (unsigned k=1;k<=i;++k) x*=real(k)/(j+1+k);
    return x;
}
struct static_triangle {
    unsigned first,second,other;
    real a,b,s,logarithm;
    // R_j=int t^j/Delta, L_j=int t^j log(mu^2/Delta)
    // Delta=b+(a-b-s)t+s t^2-i0. Only j>=1 is used.
    std::array<complex,12> R{},L{};

    // For widely separated scales a forward recurrence in 1/s is
    // ill-conditioned. The quadratic is then positive on the interval.
    // Resolve a possible boundary layer at the light end by halving
    // the distance to it. For b=0 peel log(t) off analytically.
    void smooth() {
        constexpr real node[]={.095012509837637440185L,.28160355077925891323L,
            .45801677765722738634L,.61787624440264374845L,.75540440835500303389L,
            .86563120238783174388L,.94457502307323257608L,.98940093499164993260L};
        constexpr real weight[]={.18945061045506849629L,.18260341504492358887L,
            .16915651939500253819L,.14959598881657673208L,.12462897125553387205L,
            .095158511682492784810L,.062253523938647892863L,.027152459411754094852L};
        if (!b) for (unsigned j=1;j<L.size();++j) L[j]=1.L/((j+1)*(j+1));
        const real width=!b?1:std::min(a,b)/std::max(a,b);
        for (real hi=1;hi>0;) {
            const real lo=hi>width?hi/2:0;
            for (int k=0;k<8;++k) for (int sign:{-1,1}) {
                const real r=(hi+lo+sign*node[k]*(hi-lo))/2;
                const real t=b<a?r:1-r,u=b<a?1-r:r;
                const real d=a*t*t+(a+b-s)*t*u+b*u*u;
                const real w=weight[k]*(hi-lo)/2;
                const real log=logarithm-std::log((b?d:d/t)/a);
                real power=w;
                for (unsigned j=1;j<R.size();++j) {
                    power*=t;
                    R[j]+=power/d;
                    L[j]+=power*log;
                }
            }
            hi=lo;
        }
    }

    static_triangle(unsigned i,const std::vector<real>& masses,real u,real mu):
        first(i),second((i+1)%3),other((i+2)%3),a(masses[first]),b(masses[other]),
        s(u),logarithm(std::log(mu*mu/a)) {
        if (std::max(a,b)>1.5L*s) {
            smooth();
            return;
        }
        const real pi=std::acos(-1.L),c=a-b-s;
        if (b==0 && a==s) {
            // The unpaired massless link is soft. R_1 is a distribution
            // whose endpoint and finite part are inserted below.
            for (unsigned j=2;j<R.size();++j) R[j]=1/(s*(j-1));
            for (unsigned j=0;j<L.size();++j)
                L[j]=(logarithm+2.L/(j+1))/(j+1);
            return;
        }
        if (b==0) {
            R[1]=complex(std::log(a/std::abs(a-s)),s>a?pi:0)/s;
        } else {
            const real x=s-a-b;
            const real disc=std::fma(x,x,-4*a*b)-std::fma(4*a,b,-4*a*b);
            if (x>=0 && disc==0)
                throw std::domain_error("Static triangle at pair threshold");
            if (disc<0) {
                const real h=std::sqrt(-disc);
                R[0]=2*std::atan2(h,-x)/h;
            } else if (disc==0) {
                R[0]=-2/x;
            } else {
                const real h=std::sqrt(disc);
                const real l=std::log((std::abs(x)+h)/(2*std::sqrt(a*b)));
                R[0]=x>0?complex(-2*l,2*pi)/h:complex(2*l/h);
            }
            R[1]=(std::log(a/b)-c*R[0])/(2*s);
        }
        for (unsigned j=2;j<R.size();++j)
            R[j]=(1.L/(j-1)-c*R[j-1]-b*R[j-2])/s;
        // Integration by parts with the causal logarithm on the same sheet.
        for (unsigned j=0;j+2<R.size();++j)
            L[j]=(logarithm+c*R[j+1]+2*s*R[j+2])/(j+1.L);
    }

    pair_laurent coefficient(unsigned g,unsigned x,unsigned y) const {
        const unsigned powers[]={0,x,y};
        const unsigned i=powers[first],j=powers[second],n=i+j+1,v=powers[other];
        const real w=((x+y)%2?-1:1)*beta(i,j);
        if (!g && !b && a==s && n==1)
            return {0,0,w/(2*s),w*(logarithm+2*harmonic(v))/(2*s)};
        // Integrate (-1)^l t^(i+j+1) (1-t)^v times either -1/Delta
        // or Delta^(g-1)/(2^g (g-1)!) times the continued metric trace.
        std::array<real,10> p{};
        p[n]=w;
        unsigned degree=n;
        for (unsigned k=0;k<v;++k)
            for (unsigned l=++degree;l;--l) p[l]-=p[l-1];
        for (unsigned k=1;k<g;++k) {
            degree+=2;
            for (int l=int(degree);l>=1;--l)
                p[l]=(b*p[l]+(a-b-s)*p[l-1]+(l>=2?s*p[l-2]:0))/(2*k);
        }
        pair_laurent value{};
        for (unsigned l=n;l<=degree;++l) {
            if (!g) value.finite-=p[l]*R[l];
            else {
                value.uv+=p[l]/(2*(l+1));
                value.finite+=p[l]*(L[l]+harmonic(g-1)/(l+1))*.5L;
            }
        }
        return value;
    }
};

int null_pair(const std::vector<real>& s,const std::vector<real>& m) {
    if (m.size()==3) for (unsigned i=0;i<3;++i) {
        const unsigned j=(i+1)%3,k=(i+2)%3;
        if (s[i]==0 && s[j]==s[k] && s[j]>0 && m[i]==m[j] && m[i]>0)
            return int(i);
    }
    return -1;
}

extern "C" int hepcat_collinear_box(real,real,real,real,real,real,int,int,const int*,real*);

// With three null legs and equal internal masses the three collinear
// surfaces are s=0, t=0, s+t=h. Rotate the simplex parameters with
// the invariants. The spin matrices keep their actual external momenta.
std::optional<pair_moments> collinear_box(const std::vector<real>& v,
        const std::vector<real>& m,real mu,unsigned rank) {
    if (rank>4 || m.size()!=4 || !(m[0]>0) || m[1]!=m[0] || m[2]!=m[0] || m[3]!=m[0] ||
        std::count(v.begin(),v.begin()+4,0.L)<3) return {};
    unsigned start=0;
    for (unsigned i=0;i<4;++i) if (v[i]) start=(i+1)%4;
    const real h=v[(start+3)%4];
    real s=v[4+(start%2)],t=v[5-(start%2)];
    int inv[4];
    for (unsigned j=0;j<4;++j) inv[(j+start)%4]=int(j);
    if (std::abs(s)<std::abs(t)) {
        std::swap(s,t);
        for (auto& j:inv) j=3-j;
    }
    const int chart=std::abs(t)<=std::abs(h-(s+t))?1:2;
    const real delta=chart==1?t:h-(s+t);
    if (std::abs(delta)>.0003L*m[0]) return {};
    // A two-particle threshold is not an artificial Gram zero.
    for (real x:{s,t,h}) if (x==4*m[0]) return {};
    const unsigned width=rank+1,stride=rank/2+1;
    pair_moments out{4,rank,{}};
    out.values.resize(stride*width*width*width);
    real buf[2*3*5*5*5]{};
    const real scale=std::max({m[0],std::abs(s),std::abs(t),std::abs(h)});
    for (int order:{16,24,36,52}) {
        if (!hepcat_collinear_box(s,t,h,m[0],mu,delta,order,chart,inv,buf))
            throw std::domain_error("Invalid box quadrature");
        bool stable=true;
        for (unsigned k=0;k<=rank;++k) for (unsigned j=0;j+k<=rank;++j)
            for (unsigned i=0;i+j+k<=rank;++i) for (unsigned g=0;2*g+i+j+k<=rank;++g) {
                const auto p=buf+2*(g+3*(i+5*(j+5*k)));
                const complex value(p[0],p[1]);
                auto& dst=out.values[g+stride*(i+width*(j+width*k))];
                const real base=g==2?1:g==1?1/scale:1/scale/scale;
                if (!std::isfinite(std::abs(value)))
                    throw std::domain_error("Nonfinite collinear box integral");
                if (std::abs(dst.finite-value)>5.e-13L*std::max(base,std::abs(value))) stable=false;
                dst.finite=value;
                if (g==2) dst.uv=1.L/24;
            }
        if (order>16 && stable) return out;
    }
    throw std::domain_error("Collinear box integral did not converge");
}
} // namespace

const pair_laurent& pair_moments::at(pair_indices a) const {
    const auto [m,x,y,z]=a;
    if (2*m+x+y+z>rank || (legs<4 && z) || (legs<3 && y))
        throw std::invalid_argument("Invalid symmetric moment");
    return values.at(m+(rank/2+1)*(x+(rank+1)*(y+(rank+1)*z)));
}

pair_moments tensor_moments(const std::vector<long double>& s,const std::vector<long double>& m2,
                            long double mu,unsigned rank) {
    check_integral(s,m2,mu);
    if (rank<2 || rank>8) throw std::invalid_argument("Expected tensor rank two through eight");
    const auto n=unsigned(m2.size());
    unsigned size=rank/2+1;
    for (unsigned j=1;j<n;++j) size*=rank+1;
    if (const auto i=null_pair(s,m2);i>=0) {
        const static_triangle c(i,m2,s[(i+1)%3],mu);
        pair_moments out{n,rank,{}};
        out.values.resize(size);
        for (unsigned x=0;x<=rank;++x) for (unsigned y=0;x+y<=rank;++y)
            for (unsigned g=0;2*g+x+y<=rank;++g)
                out.values[g+(rank/2+1)*(x+(rank+1)*y)]=c.coefficient(g,x,y);
        return out;
    }
    if (auto box=collinear_box(s,m2,mu,rank)) return std::move(*box);
    std::vector<long double> v(size*8);
    {
        const auto lock=integrals::lock_collier(hepcat_pair_init);
        const int error=hepcat_pair_tensor(n,rank,s.data(),m2.data(),mu*mu,v.data(),1);
        if (error) throw std::runtime_error("Tensor integral error "+std::to_string(error));
    }
    for (auto x:v) if (!std::isfinite(x)) throw std::domain_error("Nonfinite tensor integral");
    pair_moments out{n,rank,{}};
    for (unsigned i=0;i<size;++i) {
        const auto* z=v.data()+8*i;
        out.values.push_back({{z[0],z[1]},{z[2],z[3]},{z[4],z[5]},{z[6],z[7]}});
    }
    return out;
}

pair_tensor pair_integrals(const std::vector<long double>& s,
                           const std::vector<long double>& m2,long double mu,bool cubic_triangle) {
    if (cubic_triangle && m2.size()!=3)
        throw std::invalid_argument("Cubic moments require a triangle");
    check_integral(s,m2,mu);
    const auto n=m2.size();
    if (const auto i=null_pair(s,m2);i>=0) {
        const static_triangle c(i,m2,s[(i+1)%3],mu);
        pair_tensor a{};
        a.scalar=c.coefficient(0,0,0);
        a.metric=c.coefficient(1,0,0);
        for (unsigned j=0;j<2;++j) {
            a.vector[j]=c.coefficient(0,1-j,j);
            for (unsigned k=0;k<2;++k) a.tensor[j][k]=c.coefficient(0,2-j-k,j+k);
            if (cubic_triangle) a.metric_vector[j]=c.coefficient(1,1-j,j);
        }
        if (cubic_triangle)
            for (unsigned j=0;j<=3;++j) a.cubic[j]=c.coefficient(0,3-j,j);
        return a;
    }
    if (auto box=collinear_box(s,m2,mu,2)) {
        pair_tensor a{};
        a.scalar=box->at({});
        a.metric=box->at({1});
        for (unsigned i=0;i<3;++i) {
            pair_indices f{};
            ++f[1+i];
            a.vector[i]=box->at(f);
            for (unsigned j=0;j<3;++j) {
                ++f[1+j];
                a.tensor[i][j]=box->at(f);
                --f[1+j];
            }
        }
        return a;
    }
    // Each independent coefficient occupies four complex slots. The
    // Fortran bridge fills only the lower triangle, row by row.
    long double values[17*8]{};
    {
        const auto lock=integrals::lock_collier(hepcat_pair_init);
        const int error=hepcat_pair_tensor(int(n),cubic_triangle?3:2,s.data(),m2.data(),mu*mu,values,0);
        if (error) throw std::runtime_error("COLLIER coefficient error "+std::to_string(error));
    }
    for (auto x:values)
        if (!std::isfinite(x)) throw std::runtime_error("Nonfinite pair integral");
    auto entry=[&](unsigned index) {
        const auto* z=&values[8*index];
        return pair_laurent{{z[0],z[1]},{z[2],z[3]},{z[4],z[5]},{z[6],z[7]}};
    };
    pair_tensor out{};
    out.scalar=entry(0);
    out.metric=entry(1);
    unsigned slot=5;
    for (unsigned i=0;i<n-1;++i) {
        out.vector[i]=entry(2+i);
        for (unsigned j=0;j<=i;++j)
            out.tensor[i][j]=out.tensor[j][i]=entry(slot++);
    }
    if (cubic_triangle) {
        for (int i=0;i<2;++i) out.metric_vector[i]=entry(11+i);
        for (int i=0;i<4;++i) out.cubic[i]=entry(13+i);
    }
    pair_detail::pair_absorptive_cut(out,s,m2);
    return out;
}

} // namespace hepcat::sm_loop
