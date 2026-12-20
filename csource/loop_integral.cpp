#include "loop_integral.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <stdexcept>

namespace hepcat::loop_sewing::integral {
namespace {
constexpr complex I{0,1};
constexpr real eps=std::numeric_limits<real>::epsilon();
bool finite(complex z) { return std::isfinite(z.real()) && std::isfinite(z.imag()); }
void require(bool ok,const char* reason) {
    if (!ok) throw std::invalid_argument(reason);
}
real factorial(unsigned k) {
    real f=1;
    for (unsigned i=2; i<=k; ++i) f*=i;
    if (!std::isfinite(f)) throw std::overflow_error("Loop moment exceeds working precision");
    return f;
}
complex determinant(std::vector<complex>& a,std::size_t n) {
    complex d=1;
    for (std::size_t i=0; i<n; ++i) {
        auto best=i;
        for (auto k=i+1; k<n; ++k)
            if (std::abs(a[k*n+i])>std::abs(a[best*n+i])) best=k;
        if (best!=i) {
            for (auto j=i; j<n; ++j) std::swap(a[i*n+j],a[best*n+j]);
            d=-d;
        }
        const auto pivot=a[i*n+i];
        if (pivot==complex{}) return 0;
        d*=pivot;
        for (auto k=i+1; k<n; ++k) {
            const auto w=a[k*n+i]/pivot;
            for (auto j=i+1; j<n; ++j) a[k*n+j]-=w*a[i*n+j];
        }
    }
    return d;
}
std::vector<std::pair<real,real>> gauss(unsigned n) {
    std::vector<std::pair<real,real>> q(n);
    for (unsigned i=0; i<(n+1)/2; ++i) {
        real z=std::cos(std::acos(-1.L)*(i+.75L)/(n+.5L)),d=0;
        for (unsigned k=0; k<64; ++k) {
            real a=1,b=z;
            for (unsigned j=2; j<=n; ++j) {
                const real c=((2*j-1)*z*b-(j-1)*a)/j;
                a=b; b=c;
            }
            d=n*(a-z*b)/(1-z*z);
            const real dz=b/d;
            z-=dz;
            if (std::abs(dz)<8*eps) break;
            if (k==63) throw std::runtime_error("Gauss root not resolved");
        }
        const real w=1/((1-z*z)*d*d);
        q[i]={(1-z)/2,w};
        q[n-1-i]={(1+z)/2,w};
    }
    return q;
}
} // namespace

std::vector<std::pair<real,real>> unit_rule(unsigned order) {
    require(order>=2 && order<=1024,"Unsupported quadrature order");
    return gauss(order);
}

dyad momentum(complex e,complex x,complex y,complex z) {
    return {e-z,-x+I*y,-x-I*y,e+z};
}
complex inner(const dyad& p,const dyad& q) {
    return (p[0]*q[3]+p[3]*q[0]-p[1]*q[2]-p[2]*q[1])*.5L;
}
polynomial::polynomial(complex x) {
    if (x!=complex{}) terms[{}]=x;
}
polynomial polynomial::variable(unsigned i) {
    polynomial p;
    powers e{};
    e.at(i)=1;
    p.terms[e]=1;
    return p;
}
polynomial& polynomial::operator+=(const polynomial& b) {
    for (const auto& [e,c]:b.terms) if (c!=complex{}) terms[e]+=c;
    return *this;
}
polynomial& polynomial::operator-=(const polynomial& b) {
    for (const auto& [e,c]:b.terms) if (c!=complex{}) terms[e]-=c;
    return *this;
}
polynomial& polynomial::operator*=(complex x) {
    if (x==complex{}) terms.clear();
    else for (auto& term:terms) term.second*=x;
    return *this;
}
polynomial operator+(polynomial a,const polynomial& b) { return a+=b; }
polynomial operator-(polynomial a,const polynomial& b) { return a-=b; }
polynomial operator-(polynomial a) { return a*=-1; }
polynomial operator*(real x,polynomial a) { return a*=x; }
polynomial operator*(complex x,polynomial a) { return a*=x; }
polynomial operator*(const polynomial& a,const polynomial& b) {
    polynomial out;
    for (const auto& [i,x]:a.terms) if (x!=complex{})
        for (const auto& [j,y]:b.terms) if (y!=complex{} && i[5]+j[5]<=1) {
            powers e;
            for (unsigned k=0;k<6;++k) e[k]=i[k]+j[k];
            out.terms[e]+=x*y;
        }
    return out;
}

result& result::operator+=(const result& t) {
    uv+=t.uv;
    finite+=t.finite;
    return *this;
}

moment_integral::moment_integral(const std::vector<link>& input,const polynomial& numerator,
                                 settings s) : moment_integral(input,numerator,s,{}) {}

moment_integral moment_integral::scalar(const std::vector<real>& p,real mass2,settings s) {
    require((p.size()==3 || p.size()==6) && mass2>0,"Expected a massive scalar triangle or box");
    const auto n=p.size()==3?3u:4u;
    std::vector<real> d(n*n);
    for (unsigned i=0;i<n;++i) {
        const auto j=(i+1)%n;
        d[i*n+j]=d[j*n+i]=p[i];
    }
    if (n==4) {
        d[2]=d[8]=p[4];
        d[7]=d[13]=p[5];
    }
    return moment_integral(std::vector<link>(n,link{{},std::sqrt(mass2)}),1,s,d);
}

moment_integral::moment_integral(const std::vector<link>& input,const polynomial& numerator,
                                 settings s,const std::vector<real>& invariants)
    : lines(input),opt(s) {
    const auto n=lines.size();
    require(n>=1 && n<=64 && opt.scale>0 && std::isfinite(opt.scale) &&
            opt.order>=1 && opt.order<=1024 && opt.deformation>=0 && std::isfinite(opt.deformation),
            "Invalid loop integral dimensions, scale or quadrature");
    distance.resize(n*n);
    constant=true;
    for (std::size_t i=0; i<n; ++i) {
        const auto& a=lines[i];
        require(a.mass>=0 && std::isfinite(a.mass),"Invalid link mass");
        for (auto x:a.shift) require(finite(x),"Nonfinite momentum");
        normalization=std::max(normalization,a.mass*a.mass);
        constant=constant && a.mass==lines[0].mass && a.shift==lines[0].shift;
        for (std::size_t j=0; j<i; ++j) {
            dyad p{};
            for (unsigned k=0; k<4; ++k) p[k]=a.shift[k]-lines[j].shift[k];
            const auto z=inner(p,p);
            require(std::abs(z.imag())<=128*eps*std::max(1.L,std::abs(z)),
                    "Real momentum invariants required");
            const auto d=invariants.empty()?z.real():invariants.at(i*n+j);
            require(std::isfinite(d),"Nonfinite scalar invariant");
            if (d!=0) constant=false;
            distance[i*n+j]=distance[j*n+i]=d;
            normalization=std::max(normalization,std::abs(d));
            const auto m=a.mass+lines[j].mass;
            if (d>m*m && opt.deformation==0)
                throw std::domain_error("Timelike cut requires contour deformation");
            if (n>=3 && !a.mass && !lines[j].mass && d==0)
                throw std::domain_error("Possible collinear singularity needs IR subtraction");
        }
    }
    if (!normalization) {
        if (n==1) return; // scaleless power integral
        throw std::domain_error("Scaleless loop needs separate UV and IR coefficients");
    }
    for (std::size_t i=0;i<n && n>=3;++i) if (!lines[i].mass) {
        unsigned coincident=0;
        for (std::size_t j=0;j<n;++j) if (i!=j) {
            const real m=lines[j].mass;
            coincident+=std::abs(distance[i*n+j]-m*m)<128*eps*normalization;
        }
        if (coincident>=2) throw std::domain_error("Possible soft singularity needs IR subtraction");
    }
    // Box/4 on the four physical entries is d00 d11 - d01 d10.
    // For each t^(2s) the orthogonal integral supplies (-epsilon)_s.
    // A single UV pole can therefore leave a finite rational term.
    polynomial p=numerator;
    for (int r=0; !p.terms.empty(); ++r) {
        polynomial lower;
        for (const auto& [e,c]:p.terms) {
            require(finite(c),"Nonfinite spinor coefficient");
            if (c==complex{} || e[4]%2 || e[5]>1) continue;
            const int extra=int(e[4]/2);
            const int power=2+r+extra-int(n);
            const auto w=(int(n)+r)%2 ? -c : c;
            radial m{e,power,{},{}};
            if (power<0) {
                if (!extra && !e[5]) m.regular=w*factorial(-power-1);
            } else {
                const auto pole=(power%2 ? -w : w)/factorial(power);
                if (extra) {
                    if (!e[5]) m.regular=-pole*factorial(extra-1);
                } else if (e[5]) m.regular=pole;
                else {
                    m.uv=pole;
                    for (int k=1;k<=power;++k) m.regular+=pole/real(k);
                }
            }
            if (m.uv!=complex{} || m.regular!=complex{}) moments.push_back(m);
            for (unsigned i=0;i<2;++i) if (e[i] && e[3-i]) {
                auto q=e;
                --q[i]; --q[3-i];
                lower.terms[q]+=(i ? -c : c)*(real(e[i])*e[3-i]/real(r+1));
            }
        }
        p=std::move(lower);
    }
}

result moment_integral::at(const std::vector<real>& u) const {
    if (moments.empty()) return {};
    const auto n=lines.size(),h=n-1;
    std::vector<complex> x(n);
    real left=1;
    complex jac=1;
    for (std::size_t i=0;i<h;++i) {
        jac*=left;
        x[i]=left*u[i];
        left*=1-u[i];
    }
    x[h]=left;
    if (opt.deformation && !constant) {
        // Tangent displacement of the existing QED simplex. Faces stay
        // on their faces and Im F is minus a weighted variance.
        std::vector<real> g(n);
        real mean=0;
        for (std::size_t i=0;i<n;++i) {
            g[i]=lines[i].mass*lines[i].mass;
            for (std::size_t j=0;j<n;++j) g[i]-=x[j].real()*distance[i*n+j];
            mean+=x[i].real()*g[i];
        }
        complex t=-I*(opt.deformation/normalization);
        std::vector<complex> matrix(h*h);
        for (std::size_t i=0;i<h;++i) for (std::size_t j=0;j<h;++j) {
            const real dm=2*(g[j]-g[h])-lines[j].mass*lines[j].mass+lines[h].mass*lines[h].mass;
            matrix[i*h+j]=t*x[i]*(distance[i*n+h]-distance[i*n+j]-dm);
            if (i==j) matrix[i*h+j]+=1.L+t*(g[i]-mean);
        }
        jac*=determinant(matrix,h);
        for (std::size_t i=0;i<n;++i) x[i]+=t*x[i]*(g[i]-mean);
    }
    dyad center{};
    complex f{};
    for (std::size_t i=0;i<n;++i) {
        for (unsigned j=0;j<4;++j) center[j]-=x[i]*lines[i].shift[j];
        f+=x[i]*(lines[i].mass*lines[i].mass);
        for (std::size_t j=0;j<i;++j) f-=x[i]*x[j]*distance[i*n+j];
    }
    if (std::abs(f)<16*eps*normalization || (f.real()<=0 && f.imag()>=0))
        throw std::domain_error("Unresolved branch or threshold in loop integration");
    const auto log=std::log(f/(opt.scale*opt.scale));
    result out{};
    for (const auto& m:moments) {
        complex w=jac;
        for (unsigned i=0;i<4;++i)
            for (unsigned j=0;j<m.exponent[i];++j) w*=center[i];
        if (w==complex{}) continue;
        w*=std::pow(f,m.power);
        out.uv+=w*m.uv;
        out.finite+=w*(m.regular-m.uv*log);
    }
    if (!finite(out.uv) || !finite(out.finite)) throw std::overflow_error("Nonfinite loop integral");
    return out;
}
result moment_integral::sample(const std::vector<real>& u) const {
    require(u.size()==dimension(),"One coordinate per independent parameter required");
    for (const auto x:u) require(x>=0 && x<=1,"Coordinate outside the unit cube");
    return at(u);
}
result moment_integral::evaluate() const {
    if (constant) {
        // Equal denominators. At the origin the simplex Jacobian is one.
        result out=at(std::vector<real>(dimension()));
        const real volume=1/factorial(dimension());
        return {volume*out.uv,volume*out.finite};
    }
    std::size_t available=opt.max_samples;
    for (std::size_t i=0;i<dimension();++i) {
        available/=opt.order;
        if (!available) throw std::length_error("Quadrature too large. Use sample() for integration");
    }
    const auto rule=gauss(opt.order);
    std::vector<real> u(dimension());
    result out{};
    auto integrate=[&](auto& recur,std::size_t k,real w) -> void {
        if (k==u.size()) {
            const auto sample=at(u);
            out.uv+=w*sample.uv;
            out.finite+=w*sample.finite;
        } else for (const auto& [x,weight]:rule) {
            u[k]=x;
            recur(recur,k+1,w*weight);
        }
    };
    integrate(integrate,0,1);
    return out;
}
} // namespace hepcat::loop_sewing::integral
