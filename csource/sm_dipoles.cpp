#include "sm_dipoles.hpp"
#include "sm_gluon_loop.hpp"
#include "reduce.hpp"
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace hepcat::sm_loop::dipoles {
namespace {
using loop_sewing::integral::inner;
const real pi = std::acos(-1.L);

void require(bool condition, const char* message) {
    if (!condition) throw std::invalid_argument(message);
}
bool finite(complex x) { return std::isfinite(x.real()) && std::isfinite(x.imag()); }

// Factor p = u u^dagger by pivoting on its larger diagonal entry. Using
// |<ij>|^2 instead of a difference of large energies protects small angles.
using spinor = std::array<complex,2>;
spinor decompose(const dyad& p) {
    const real a=p[0].real(), b=p[3].real(), scale=std::max(a,b);
    const real tol=1e-11L*scale;
    require(scale>0 && std::all_of(p.begin(),p.end(),finite) &&
            std::abs(p[0].imag())<=tol && std::abs(p[3].imag())<=tol &&
            std::abs(p[1]-std::conj(p[2]))<=tol &&
            std::abs(a*b-std::norm(p[1]))<=tol*scale,
            "Expected a massless outgoing momentum dyad");
    const real u=std::sqrt(scale);
    return a>=b ? spinor{u,p[2]/u} : spinor{p[1]/u,u};
}
real invariant(const spinor& a, const spinor& b) {
    return std::norm(a[0]*b[1]-a[1]*b[0]);
}

// Both the numerical kernel and its exact HEPCAT export use these operations.
struct symbolic {
    Algebra& a;
    Id id;
    symbolic operator+(symbolic b) const { return {a,a.add({id,b.id})}; }
    symbolic operator*(symbolic b) const { return {a,a.mul({id,b.id})}; }
    symbolic operator-(symbolic b) const { return *this+symbolic{a,a.integer(-1)}*b; }
    symbolic operator/(symbolic b) const { return *this*symbolic{a,a.pow(b.id,-1)}; }
};
struct exact_numbers {
    Algebra& a;
    symbolic operator()(long n) const { return {a,a.integer(n)}; }
};
constexpr auto numbers=[](long n){ return real(n); };

// Four-dimensional, labeled real particles. The gg symmetry factor belongs
// to phase space. The color insertion already contains the signed generator
// product. The transverse correlation is essential before azimuthal averaging.
// Catani and Seymour, hep-ph/9605323, Eqs. (5.7)-(5.9).
template<class T, class Num>
T kernel(splitting type, T y, T z, T w, T b, T linear, unsigned nc, Num n) {
    const T one=n(1), two=n(2);
    switch (type) {
    case splitting::qg: return (two/(w+y*z)-one-z)*b;
    case splitting::gg:
        return two*((one/(w+y*z)+one/(z+y*w)-two)*b+two*z*w*linear);
    case splitting::qqbar: return (b-n(4)*z*w*linear)/(two*n(nc));
    }
    throw std::invalid_argument("Unknown final-state splitting");
}

// Coefficients multiplying each ordered pair after the unresolved integration,
// divided by C_i. The gg kernel enters with weight 1/2, qqbar with weight nf.
// The real term is four-dimensional; the integrated term keeps the regulator
// contributions to the finite coefficient. Eqs. (5.32)-(5.34) and (7.26).
template<class T, class Num>
std::pair<T,T> coefficients(parton p, unsigned nf, unsigned nc, T pi2, Num n) {
    if (p==parton::gluon)
        return {n(11)/n(6)-n(nf)/(n(3)*n(nc)),
                n(50)/n(9)-pi2/n(2)-n(8)*n(nf)/(n(9)*n(nc))};
    return {n(3)/n(2),n(5)-pi2/n(2)};
}
template<class T, class Num>
std::array<T,3> insertion(parton i, parton k, unsigned nf, unsigned nc,
                          T pi2, T log_ratio, T color, Num n) {
    const auto a=coefficients(i,nf,nc,pi2,n), b=coefficients(k,nf,nc,pi2,n);
    const auto g=a.first+b.first;
    const auto sign=n(-1)*color;
    return {sign*n(2),sign*(g+n(2)*log_ratio),
            sign*(a.second+b.second+log_ratio*(g+log_ratio))};
}

void check(const std::vector<parton>& legs, const std::vector<pair>& pairs,
           real born, real mu2, unsigned nc) {
    const auto count=legs.size();
    require(nc>=2 && count>=2 && std::isfinite(born) && born>=0 &&
            std::isfinite(mu2) && mu2>0, "Invalid color space, Born weight or squared scale");
    require(pairs.size()==count*(count-1)/2, "Supply one signed color weight for every pair");
    std::vector<bool> seen(count*count);
    std::vector<real> sums(count);
    for (const auto& p:pairs) {
        require(p.i<p.k && p.k<count && !seen[count*p.i+p.k] &&
                p.invariant>0 && std::isfinite(p.invariant) && std::isfinite(p.color),
                "Invalid massless final-state color pair");
        seen[count*p.i+p.k]=true;
        sums[p.i]+=p.color;
        sums[p.k]+=p.color;
    }
    for (unsigned i=0;i<count;++i) {
        const real casimir=legs[i]==parton::gluon ? real(nc) : (real(nc)-1.L/nc)/2;
        require(std::abs(sums[i]+casimir*born)<=1e-9L*casimir*born,
                "Color conservation failed for the final-state Born weight");
    }
}
} // namespace

mapping map(const dyad& i, const dyad& j, const dyad& k) {
    const auto u=decompose(i), v=decompose(j), r=decompose(k);
    const real ij=invariant(u,v), ik=invariant(u,r), jk=invariant(v,r);
    const real sum=ik+jk, total=sum+ij;
    require(ij>0 && ik>0 && jk>0 && std::isfinite(total),
            "Dipole undefined on an exact unresolved boundary");
    const real y=ij/total, z=ik/sum, w=jk/sum, recoil=ij/sum;
    mapping out{{},{},{},ij,y,z,w};
    const real norm=std::sqrt(ij*z*w);
    for (unsigned a=0;a<4;++a) {
        out.spectator[a]=(total/sum)*k[a];
        out.parent[a]=i[a]+j[a]-recoil*k[a];
        // Project z*p_i - w*p_j orthogonal to both mapped dyads. The
        // polarization differs from this combination only by the parent.
        out.polarization[a]=(w*i[a]-z*j[a]+(z-w)*recoil*k[a])/norm;
    }
    return out;
}

real linear_color(const mapping& m, const dyad& plus, const dyad& minus,
                  real color, complex mixed) {
    // With a real transverse polarization, its two components in a circular
    // basis are the conjugates of the corresponding dyad contractions.
    const auto component=[&](const dyad& e) {
        require(std::abs(inner(e,m.parent))<=1e-9L*
                (m.parent[0].real()+m.parent[3].real()),
                "Polarization is not transverse to the mapped parent");
        return -std::conj(inner(e,m.polarization));
    };
    const auto a=component(plus), b=component(minus);
    require(std::abs(std::norm(a)-.5L)<1e-8L && std::abs(std::norm(b)-.5L)<1e-8L &&
            std::abs(inner(plus,plus))<1e-8L && std::abs(inner(minus,minus))<1e-8L &&
            std::abs(std::abs(inner(plus,minus))-1)<1e-8L && finite(mixed),
            "Expected two normalized circular polarizations and a finite interference");
    return color/2+2*std::real(std::conj(a)*b*mixed);
}

real local(splitting type, const mapping& m, real alpha_s, real color,
           std::optional<real> linear, unsigned nc) {
    require(nc>=2 && alpha_s>=0 && std::isfinite(alpha_s) && std::isfinite(color) &&
            m.sij>0 && m.y>0 && m.zi>0 && m.zj>0 &&
            (type==splitting::qg || (linear && std::isfinite(*linear))),
            "Invalid dipole or missing gluon polarization correlation");
    return -8*pi*alpha_s/m.sij*kernel(type,m.y,m.zi,m.zj,color,linear.value_or(0),nc,numbers);
}

real subtractor(const std::vector<leg>& legs, real alpha_s,
                const born_evaluator& evaluate, unsigned nc) {
    require(legs.size()>=3 && evaluate && nc>=2 && std::isfinite(alpha_s) && alpha_s>=0,
            "Expected at least three colored final particles and a Born evaluator");
    real sum=0;
    for (unsigned a=0;a<legs.size();++a) for (unsigned b=a+1;b<legs.size();++b) {
        const auto x=legs[a].type, y=legs[b].type;
        unsigned i=a,j=b;
        splitting type;
        if (x==parton::gluon && y==parton::gluon) type=splitting::gg;
        else if (x==parton::gluon || y==parton::gluon) {
            type=splitting::qg;
            if (x==parton::gluon) std::swap(i,j);
        } else if (x!=y && legs[a].flavor==legs[b].flavor) type=splitting::qqbar;
        else continue;
        for (unsigned k=0;k<legs.size();++k) if (k!=i && k!=j) {
            const auto m=map(legs[i].p,legs[j].p,legs[k].p);
            channel c{i,j,k,type,m,legs,i-(j<i),k-(j<k)};
            c.reduced.erase(c.reduced.begin()+j);
            auto& parent=c.reduced[c.ii];
            if (type!=splitting::qg) parent={parton::gluon,0,m.parent};
            else parent.p=m.parent;
            c.reduced[c.kk].p=m.spectator;
            const auto weights=evaluate(c);
            sum+=local(type,m,alpha_s,weights.first,weights.second,nc);
        }
    }
    return sum;
}

current_terms integrated(const std::vector<parton>& legs, const std::vector<pair>& pairs,
                         real born, real mu2, unsigned nf, unsigned nc) {
    check(legs,pairs,born,mu2,nc);
    current_terms sum{};
    for (const auto& p:pairs) {
        const auto term=insertion(legs[p.i],legs[p.k],nf,nc,pi*pi,
                                  std::log(mu2)-std::log(p.invariant),p.color,numbers);
        sum.double_pole+=term[0];
        sum.single_pole+=term[1];
        sum.finite+=term[2];
    }
    return sum;
}

current_terms virtual_poles(const std::vector<parton>& legs, const std::vector<pair>& pairs,
                            real born, real mu2, unsigned nf, unsigned nc) {
    check(legs,pairs,born,mu2,nc);
    std::vector<color_leg> reps;
    std::vector<color_exchange> exchange;
    for (auto x:legs)
        reps.push_back(x==parton::gluon ? color_leg::adjoint : color_leg::fundamental);
    for (const auto& p:pairs) exchange.push_back({p.i,p.k,p.invariant,p.color});
    const auto poles=massless_virtual_poles(reps,exchange,mu2,nf,nc);
    return {2*poles.double_pole.real(),2*poles.single_pole.real(),0};
}

symbolic_terms integrated_formula(const std::vector<parton>& legs, unsigned nf, unsigned nc) {
    require(nc>=2 && legs.size()>=2, "Invalid number of colors or colored legs");
    Algebra a;
    const exact_numbers n{a};
    const symbolic pi2{a,a.pow(a.atom("Pi"),2)}, mu2{a,a.atom("mu2")};
    std::array<std::vector<Id>,3> terms;
    for (unsigned i=0;i<legs.size();++i) for (unsigned k=i+1;k<legs.size();++k) {
        const auto suffix=std::to_string(i+1)+(legs.size()<10 ? "" : "x")+std::to_string(k+1);
        const symbolic color{a,a.atom("B"+suffix)}, s{a,a.atom("s"+suffix)};
        const symbolic l{a,a.call("Log",{(mu2/s).id})};
        const auto term=insertion(legs[i],legs[k],nf,nc,pi2,l,color,n);
        for (unsigned j=0;j<3;++j) terms[j].push_back(term[j].id);
    }
    const std::vector<std::string> masses(legs.size(),"0");
    const auto coeff=[&](unsigned i){ return amp_expression(a,a.add(terms[i]),masses); };
    return {coeff(0),coeff(1),coeff(2)};
}

amp_expression local_formula(splitting type, unsigned nc) {
    require(nc>=2, "Expected SU(N) with N>=2");
    Algebra a;
    const auto symbol=[&](const char* name){ return symbolic{a,a.atom(name)}; };
    const exact_numbers n{a};
    const auto weight=kernel(type,symbol("y"),symbol("zi"),symbol("zj"),
                             symbol("Bik"),symbol("Blinear"),nc,n);
    const auto value=n(-8)*symbol("Pi")*symbol("alphaS")*weight/symbol("sij");
    return amp_expression(a,value.id,{"0","0","0"});
}
} // namespace hepcat::sm_loop::dipoles
