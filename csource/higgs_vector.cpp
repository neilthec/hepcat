// Close a pair of minimal charged spin-one currents in h -> gamma gamma and Z gamma.
// The cycle is kept open until the charged spin sums have been taken.
// No four-point amplitude table or loop form factor enters this file.
#include "higgs_vector.hpp"
#include "higgs_triangle.hpp"
#include "higgs_zgamma_moments.hpp"
#include "sewing_model.hpp"
#include "validation_numeric.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <stdexcept>
#include <vector>

namespace hepcat::sm_loop {
namespace {
using real = long double;
using complex = std::complex<real>;
using rational = mpq_class;
using weights = std::array<rational,3>;

// Units of the charged mass. x,y,z are the three inverse propagators,
// t=(k,h), u=(ell,a), v=(ell,b) for the transverse photon dyads.
// All bracket contractions and cancellations here are exact.
enum variable { X,Y,Z,T,U,V,R, variables };
using powers = std::array<int,variables>;
struct polynomial {
    std::map<powers,rational> terms;
    polynomial() = default;
    polynomial(int c) { if (c) terms[{}]=c; }
    static polynomial var(variable i) {
        powers p{}; ++p[i];
        polynomial a; a.terms[p]=1;
        return a;
    }
    void add(powers p, const rational& c) {
        if (c==0) return;
        auto& a=terms[p];
        a+=c;
        if (a==0) terms.erase(p);
    }
    friend polynomial operator+(polynomial a,const polynomial& b) {
        for (const auto& [p,c] : b.terms) a.add(p,c);
        return a;
    }
    friend polynomial operator*(polynomial a, const rational& c) {
        if (c==0) return {};
        for (auto& entry:a.terms) entry.second*=c;
        return a;
    }
    friend polynomial operator*(const polynomial& a,const polynomial& b) {
        polynomial r;
        for (const auto& [p,c]:a.terms) for (const auto& [q,d]:b.terms) {
            powers n{};
            for (int i=0;i<variables;++i) n[i]=p[i]+q[i];
            r.add(n,c*d);
        }
        return r;
    }
};
const auto x=polynomial::var(X), y=polynomial::var(Y), z=polynomial::var(Z);
const auto t=polynomial::var(T), u=polynomial::var(U), v=polynomial::var(V);
const auto mass2=polynomial::var(R); // second neutral invariant, in charged mass units

// Linear combinations of five *bispinors*. Pair only via
// (A,B) = tr[A adj(B)]/2. No off-shell polarization spinor is needed.
using wave=std::array<int,5>;
constexpr wave ell{1,0,0,0,0}, k{0,1,0,0,0}, h{0,0,1,0,0};
constexpr wave a{0,0,0,1,0}, b{0,0,0,0,1};
wave operator+(wave r,const wave& q) {
    for (int i=0;i<5;++i) r[i]+=q[i];
    return r;
}
wave operator-(wave r) { for (auto& c:r) c=-c; return r; }

// Both photon dyads are transverse to k and h. In these phases their
// off-diagonal entries are (sqrt(2),0) and (0,-sqrt(2)) for ++, with
// the two entries interchanged for --. The determinant pairing gives
// one for equal helicities and zero for opposite helicities.
struct spin_frame {
    int ab;
    polynomial grams[5][5];
    explicit spin_frame(int transverse, bool massive=false) : ab(transverse) {
        const auto r=massive ? mass2 : polynomial{};
        grams[0][0]=x+1;
        grams[0][1]=grams[1][0]=(x+y*rational(-1))*rational(1,2);
        grams[0][2]=grams[2][0]=(z+x*rational(-1)+r*rational(-1))*rational(1,2);
        grams[2][2]=r;
        grams[0][3]=grams[3][0]=u;
        grams[0][4]=grams[4][0]=v;
        grams[1][2]=grams[2][1]=t;
        grams[3][4]=grams[4][3]=ab;
    }
    polynomial pair(const wave& i,const wave& j) const {
        polynomial r;
        for (int p=0;p<5;++p) if (i[p])
            for (int q=0;q<5;++q) if (j[q])
                r=r+grams[p][q]*rational(i[p]*j[q]);
        return r;
    }
};

// A term is a multiple of the identity or a rank-one map B -> L(R,B).
// The trace of an outer product is (R,L). The identity on two-by-two
// spinor matrices has trace four, including in dimensional reduction.
struct term {
    polynomial c;
    wave left{},right{};
    bool scalar() const { return left==wave{}; }
};
using link=std::vector<term>;
link spin_sum(wave p) { return {{1},{-1,p,p}}; }

link emission(const spin_frame& f, wave p, wave photon, wave probe) {
    // The cyclic three-spinor contraction before resolving photon helicity.
    // The ports carry p and -(p+photon), with the photon entering.
    return {{f.pair(p+p+photon,probe)},
            {-1,p+photon+photon,probe},{1,probe,photon+(-p)}};
}

polynomial close(const spin_frame& f, std::initializer_list<link> links) {
    link chain{{1}};
    for (const auto& next:links) {
        link r;
        for (const auto& i:chain) for (const auto& j:next) {
            auto c=i.c*j.c;
            if (c.terms.empty()) continue;
            if (i.scalar()) r.push_back({c,j.left,j.right});
            else if (j.scalar()) r.push_back({c,i.left,i.right});
            else {
                c=c*f.pair(i.right,j.left);
                if (!c.terms.empty()) r.push_back({c,i.left,j.right});
            }
        }
        chain=std::move(r);
    }
    polynomial value;
    for (const auto& i:chain)
        value=value+i.c*(i.scalar()?polynomial(4):f.pair(i.right,i.left));
    return value;
}

polynomial sew(const spin_frame& f, wave A, wave B, const weights& q) {
    const wave p=ell+(-k), r=ell+h;
    const auto first=close(f,{spin_sum(p),emission(f,p,k,A),spin_sum(ell),
                              emission(f,ell,h,B),spin_sum(r)});
    // Reverse order and change the integration variable ell -> -ell.
    const auto second=close(f,{spin_sum(-r),emission(f,-r,h,B),spin_sum(-ell),
                               emission(f,-ell,k,A),spin_sum(-p)});
    // Two open photon ports. Do not also use a helicity-resolved
    // emission that already contains part of this local product.
    const link local{{f.pair(A,B)*q[0]},
                     {polynomial(1)*q[1],A,B},{polynomial(1)*q[2],B,A}};
    return first+second+x*close(f,{spin_sum(p),local,spin_sum(r)})*rational(-1);
}

// Cancel inverse propagators *after* forming the cyclic trace. Integral
// basis: tadpole A, bubble B(s), scalar triangle C, transverse moment I.
// The translations below hold in the regulated integrals. In particular
// integral x/(y z) = A-t B, since <ell>_(yz) = (k-h) B/2.
struct integrals {
    polynomial tadpole,bubble,neutral_bubble,triangle,moment;
    rational uv_norm=0;
};
integrals reduce(const polynomial& numerator, int ab) {
    integrals r;
    for (auto [p,c]:numerator.terms) {
        const int i=p[X],j=p[Y],l=p[Z];
        const int trans=p[U]+p[V];
        if (trans%2) continue; // odd under transverse reflection
        powers s{}; s[T]=p[T]; s[R]=p[R];
        if (trans) {
            if (p[U]!=1 || p[V]!=1 || i+j)
                throw std::logic_error("Unsupported transverse tensor moment");
            // Integral of U V/(X Y) is (a,b) A/2. Shift along the
            // massless leg and integrate the transverse derivative in D.
            if (!l) r.moment.add(s,c*ab);
            else if (l==1) r.tadpole.add(s,c*ab/2);
            else throw std::logic_error("Unexpected transverse bubble rank");
        } else if (i+j+l==0) {
            r.triangle.add(s,c);
        } else if (i==1 && j+l==0) {
            r.bubble.add(s,c);
        } else if (j==1 && i+l==0) {
            r.neutral_bubble.add(s,c);
        } else if (j==2 && i+l==0) {
            // Y/(X Z) = A + t B(q^2) after integration.
            r.tadpole.add(s,c);
            ++s[T]; r.neutral_bubble.add(s,c);
        } else if (i==2 && j+l==0) {
            r.tadpole.add(s,c);
            ++s[T]; r.bubble.add(s,-c);
        } else if (i+j+l==2 && i<=1 && j<=1 && l<=1) {
            r.tadpole.add(s,c);
        } else if (i==1 && (j==2 || l==2) && j+l==2) {
            // E.g. y/z -> (k+h)^2/z after translation.
            auto st=s; ++st[T]; r.tadpole.add(st,2*c);
            ++s[R]; r.tadpole.add(s,c);
        } else if (i+j+l==3 && i<=2 && j<=2 && l<=2) {
            // X/Z or Z/X leaves q^2 A. X/Y and Y/X differ by
            // a null shift. XYZ cancels all three inverse propagators.
            if (j==1 && (i==2 || l==2)) { ++s[R]; r.tadpole.add(s,c); }
        } else throw std::logic_error("Unexpected inverse propagator in the spin-one cycle");
    }
    // D=4-2 epsilon for loop integration. 4I and B have the same pole.
    if (!r.neutral_bubble.terms.empty())
        throw std::logic_error("Neutral bubble did not cancel");
    const auto pole=r.moment*rational(1,4)+r.bubble;
    for (const auto& entry:pole.terms) r.uv_norm+=abs(entry.second);
    for (const auto& entry:r.tadpole.terms) r.uv_norm+=abs(entry.second);
    if (r.uv_norm!=0)
        throw std::logic_error("Uncancelled UV terms in the charged-vector sewing");
    return r;
}

real coefficient(const polynomial& q,int power, real r) {
    real result=0;
    for (const auto& [p,c] : q.terms)
        if (p[T]==power) result+=c.get_d()*std::pow(r,p[R]);
    return result;
}
struct projection {
    real scalar, moment, limit, uv_norm;
    complex value;
};
projection project(const spin_frame& f, wave A, wave B, const weights& q,
                   real tau, const triangle_moments& j, real r2=0) {
    const auto r=reduce(sew(f,A,B,q),f.ab);
    // 4 I - B = -4 t integral(alpha beta/Delta) by integration by
    // parts on the parameter triangle. For a massive second leg the
    // extra term is r2 * integral(y-2y^2)/Delta = 0 by folding y
    // with 1-y after x=(1-y)u. C = -integral(1/Delta).
    // Divide by the transverse tensor t, retaining the polynomial from
    // the actual spin sums. Its high-energy limit follows from
    // J0 -> 0 and t Jxy = (J0-area)/2, where area=1/2.
    for (const auto& e:r.triangle.terms)
        if (e.first[T]!=1) throw std::logic_error("Unexpected scalar triangle degree");
    for (const auto& e:r.moment.terms)
        if (e.first[T]>1) throw std::logic_error("Unexpected transverse moment degree");
    const real c=-coefficient(r.triangle,1,r2);
    const real slope=-coefficient(r.moment,1,r2);
    const real m=-coefficient(r.moment,0,r2)+slope*tau;
    return {c,m,-slope/4,r.uv_norm.get_d(),c*j.one+m*j.xy};
}

real coupling(const model& sm,const validation::parameters& params,
              const std::string& neutral) {
    for (const auto& row:sm.vertices()) {
        if (row.legs!=std::vector<std::string>{"W+","W-",neutral}) continue;
        const auto g=validation::evaluate_scalar(sm.algebra(),row.factor,params);
        if (g.imag()!=0 || !std::isfinite(g.real()) || !g.real())
            throw std::invalid_argument("Expected a real nonzero charged-vector coupling");
        return g.real();
    }
    throw std::invalid_argument("Missing ordered W+,W-,"+neutral+" cubic input");
}
weights contact_weights(const model& sm,bool za) {
    if (!za) {
        const auto prepared=make_sewing_model(sm);
        const auto& contacts=prepared.blocks.open_contacts;
        const auto pair=contacts.find({"A.+","A.-","W+","W-"});
        if (pair==contacts.end()) throw std::invalid_argument("Missing minimal charged-vector photon pair");
        const auto& w=pair->second;
        return {4*w[0],2*(w[1]+w[2]),2*(w[2]+w[1])};
    }
    const auto prepared=make_sewing_model(sm);
    const auto& open=prepared.blocks.open_contacts;
    // With the charged legs ordered W+,W- the massive neutral corner
    // removes the -1/2 photon conversion. Both orders are required.
    const auto& w=open.at({"A.+","W+","W-","Z"});
    if (w!=open.at({"A.-","W+","W-","Z"}))
        throw std::invalid_argument("Different photon helicity couplings in the open Z pair");
    return {-2*w[0],-w[1]-w[2],-w[2]-w[1]};
}
} // namespace

// Return the coefficients of 1 and xy in the common parameter measure.
// The numerator is reduced before any mass or integration is supplied.
std::pair<Id,Id> vector_density(const model& sm,Algebra& arena,bool za,Id t,Id r) {
    const spin_frame axis(1,za);
    const auto integral=reduce(sew(axis,a,b,contact_weights(sm,za)),axis.ab);
    auto coefficient=[&](const polynomial& poly,bool scalar) {
        std::vector<Id> terms;
        for (const auto& [p,c]:poly.terms) {
            if (p[T]>1 || (scalar && p[T]!=1))
                throw std::logic_error("Unexpected transverse triangle degree");
            terms.push_back(arena.mul({arena.exact(-c),p[R]?arena.pow(r,p[R]):arena.integer(1),
                                       scalar || !p[T]?arena.integer(1):t}));
        }
        return arena.add(terms);
    };
    return {coefficient(integral.triangle,true),coefficient(integral.moment,false)};
}

vector_result higgs_vector(const model& sm,real mh,real mw,unsigned order) {
    if (!std::isfinite(mh) || !std::isfinite(mw) || mh<=0 || mw<=0)
        throw std::invalid_argument("Expected positive finite h and W masses");
    if (sm.is_feynman() || sm.has_sewing_flags())
        throw std::invalid_argument("Use the elementary constructive model");
    // The tree constructor certifies the two minimal helicities and the
    // scalar contraction, and collects the regular difference of their
    // spin sums. Read its *open* pair, before helicity projection. Each
    // normalized photon dyad contributes sqrt(2). Interchange the photon
    // ports and add the two antisymmetric products exactly once.
    const auto q=contact_weights(sm,false);
    const auto p=validation::model_parameters(sm,{{"MW",mw},{"Mh",mh}});
    auto parameter=[&](const std::string& name) {
        for (const auto& entry:sm.variables())
            if (entry.name==name)
                return validation::evaluate_scalar(sm.algebra(),entry.symbol,p).real();
        throw std::invalid_argument("Missing parameter "+name);
    };
    const real ee=parameter("EE"), sw=parameter("SW");
    if (!(ee>0 && sw>0 && sw<1)) throw std::invalid_argument("Invalid electromagnetic inputs");
    const real photon=coupling(sm,p,"A.+")*coupling(sm,p,"A.-")*mw*mw/(2*ee*ee);
    const real higgs=-coupling(sm,p,"h")*mw*sw/ee;
    const real s=(mh/mw)*(mh/mw);
    const auto j=integrate_triangle(s,order);
    const spin_frame aligned(1),orthogonal(0);
    const auto plus=project(aligned,a,b,q,s/2,j);
    auto eval=[&](const spin_frame& f,wave first,wave second) {
        return project(f,first,second,q,s/2,j).value;
    };
    // Shift the other photon by its momentum as well, so these Ward
    // tests sample the longitudinal coefficient rather than just an
    // odd transverse integral. Reverse the dyads for the -- channel.
    return {plus.value,photon*higgs*plus.value,
            eval(aligned,k,b+h),eval(aligned,a+k,h),
            eval(orthogonal,a,b),eval(aligned,b,a),
            plus.uv_norm,plus.scalar,plus.moment,plus.limit};
}

zgamma_vector_result higgs_zgamma_vector(const model& sm,real mh,real mz,
                                         real mw,unsigned order) {
    if (!std::isfinite(mh) || !(mh>mz && mz>mw && mw>0) ||
        sm.is_feynman() || sm.has_sewing_flags())
        throw std::invalid_argument("Use the elementary SM with finite mh > mz > mw > 0");
    const auto q=contact_weights(sm,true);
    const real sw=std::sqrt((1-mw/mz)*(1+mw/mz));
    const auto p=validation::model_parameters(sm,{{"MW",mw},{"Mh",mh},{"SW",sw}});
    real ee=0;
    for (const auto& entry:sm.variables()) if (entry.name=="EE")
        ee=validation::evaluate_scalar(sm.algebra(),entry.symbol,p).real();
    if (!(ee>0 && std::isfinite(ee))) throw std::invalid_argument("Invalid electric charge");
    const real gA=coupling(sm,p,"A.+")*mw/(std::sqrt(2.L)*ee);
    const real gZ=-coupling(sm,p,"Z")*std::sqrt(2.L)*mw/ee;
    const real gh=-coupling(sm,p,"h")*mw*sw/ee;
    const real s=(mh/mw)*(mh/mw), r=(mz/mw)*(mz/mw);
    const auto integral=integrate_zgamma(s,r,order);
    triangle_moments j;
    j.one=integral.one;
    j.xy=integral.xy;
    const spin_frame aligned(1,true),orthogonal(0,true);
    auto eval=[&](const spin_frame& f,wave first,wave second) {
        return project(f,first,second,q,(s-r)/2,j,r);
    };
    const auto plus=eval(aligned,a,b);
    // k and h span the longitudinal plane. Test both longitudinal
    // components with a photon momentum substitution before combining.
    const auto kk=eval(aligned,k,k).value, kh=eval(aligned,k,h).value;
    const auto ak=eval(aligned,a,k).value, ah=eval(aligned,a,h).value;
    return {plus.value,gA*gZ*gh*plus.value,eval(aligned,b,a).value,
            eval(orthogonal,a,b).value,ah-2*r/(s-r)*ak,kh-2*r/(s-r)*kk,
            kh,plus.uv_norm,plus.scalar,plus.moment,plus.limit};
}
} // namespace hepcat::sm_loop
