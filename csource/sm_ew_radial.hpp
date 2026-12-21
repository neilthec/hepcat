#pragma once
#include <array>
#include <map>
#include <stdexcept>

namespace hepcat::sm_loop::ew_detail {
// Scalar products mean half the trace against the adjugate. P+L+R=0.
// X and Y are the two radial denominators. Keeping them as variables
// preserves the one-link and local remainders of the contractions.
enum slot { X,Y,S,EP,EL,nslots }; // S=s, EP=(e,P), EL=(e,L), (e,e)=1
using power=std::array<int,nslots>;
template<class R> struct product {
    std::map<power,R> terms;
    product()=default;
    product(R c) { if (!(c==0)) terms[{}]=c; }
    product(int c):product(R(c)) {}
    static product symbol(slot i) {
        power p{}; p[i]=1;
        product a; a.terms[p]=1; return a;
    }
    friend product operator+(product a,const product& b) {
        for (const auto& [p,c]:b.terms) a.terms[p]=a.terms[p]+c;
        return a;
    }
    friend product operator*(const product& a,const product& b) {
        product out;
        for (const auto& [p,c]:a.terms) for (const auto& [q,d]:b.terms) {
            power r{};
            for (int i=0;i<nslots;++i) r[i]=p[i]+q[i];
            out.terms[r]=out.terms[r]+c*d;
        }
        return out;
    }
    friend product operator-(const product& a,const product& b) {return a+(-1)*b;}
};
template<class R> product<R> square(const product<R>& p) { return p*p; }

// The same determinant algebra and pinches for numerical moments with
// slopes and for exact algebra nodes. Only the moment operations differ.
// Dyadic retains the coefficient of (e,P)^2 before any projection.
// With the radial continuation (e,P)^2=-s in the parallel projection.
template<class Rules,bool Dyadic=false> struct radial : Rules {
    using Rules::Rules;
    // Reuse the already integrated bubble for a different contraction.
    template<bool Other> explicit radial(const radial<Rules,Other>& x):Rules(x) {}
    using Rules::a;
    using Rules::b;
    using Rules::left;
    using Rules::right;
    using Rules::t;
    using F=typename Rules::term;
    using R=typename Rules::coefficient;
    F moment(power n,bool parallel) const {
        const int k=n[EL],r=n[EP];
        if (n[X] && n[Y]) return {}; // no scale survives
        if (Dyadic ? k+r==0 : !parallel && r) return {};
        if (k+r!=0 && k+r!=2) throw std::logic_error("Expected a pair of external ends");
        auto pp=[&](F f){
            if constexpr (Dyadic) return f;
            return parallel ? (-1)*this->times(f) : F{};
        };
        F f{};
        if (!n[X] && !n[Y]) {
            if (k==2) f=(Dyadic ? F{} : (-this->half)*t.A)+pp(t.B[2]);
            else if (k==1) f=(-1)*pp(t.B[1]);
            else f=r ? pp(t.B[0]) : t.B[0];
        } else {
            const bool x=n[X]!=0;
            f=(-1)*(x ? right : left);
            const int degree=n[X]+n[Y];
            if (degree!=1 && !(degree==2 && k==0)) throw std::logic_error("Unexpected pinched moment");
            if (degree==2) f=(x?a-b:b-a)*f-this->times(f);
            if (k==2) f=(x ? pp(f) : F{})-(Dyadic ? F{} : (x?b:a)*this->average(f));
            else if (k==1) f=x ? (-1)*pp(f) : F{};
            else if (r) f=pp(f);
        }
        for (int i=0;i<n[S];++i) f=this->times(f);
        return f;
    }
    F close(const product<R>& p,bool parallel) const {
        F f{};
        for (const auto& [n,c]:p.terms) if (!(c==0)) f=f+c*moment(n,parallel);
        return f;
    }
};

// Sew two cyclic products of three open dyads. On the pole the two
// symmetric spin indices retain the traceless part of the matrix in
// its rest frame. After reducing the determinant there, this acts on
// a test dyad u as u-L(L,u)/m^2. Rotation to the radial contour changes
// the minus to a plus. For the photon use the open tree pairing itself.
// No polarization state is assigned to a loop momentum.
template<class Rules,bool Dyadic> auto cyclic(const radial<Rules,Dyadic>& z,bool parallel) {
    if (parallel && !Dyadic) {
        // Contract P at both open ends before taking moments. For
        // X=L^2+a, Y=R^2+b and H=L^2 R^2-(L.R)^2, the numerator
        // times P^2 is (D-1)(R^2-L^2)^2 + H(2+R^2/a+L^2/b).
        // Omit a reciprocal mass on a massless link. No inverse of
        // the transfer is needed: (a-b)(B(s)-B(0))/s = 2B1-B0.
        const auto delta=z.a-z.b;
        const auto tad=z.left+z.right;
        auto radial=tad;
        if (!(delta==0)) radial=radial+delta*(2*z.t.B[1]-z.t.B[0]);
        auto result=radial-z.dimension(radial);
        // Cancel X or Y first. The angular average of H/P^2 on
        // one link is -m^2(1-1/D). Equal massive links then leave
        // only tadpoles, including at zero transfer.
        auto rest=typename Rules::coefficient(2);
        if (!(z.a==0)) {
            result=result+(z.left-z.average(z.left));
            rest=rest-z.b/z.a;
        }
        if (!(z.b==0)) {
            result=result+(z.right-z.average(z.right));
            rest=rest-z.a/z.b;
        }
        if (!(z.a==0) && delta==0) return result;
        return result+(z.half*rest)*(z.t.A-z.dimension(z.t.A));
    }
    using product=ew_detail::product<typename Rules::coefficient>;
    const auto x=product::symbol(X),y=product::symbol(Y),pp=0-product::symbol(S);
    const auto ep=product::symbol(EP),el=product::symbol(EL),er=0-ep-el;
    const auto ll=x-z.a,rr=y-z.b;
    const auto pl=z.half*(rr-ll-pp),pr=0-pp-pl;
    // N(u,v)=(e,L-R)(u,v)+(e,u)(P-L,v)+(e,v)(R-P,u).
    const auto d=el-er,f=ep-el,h=er-ep;
    auto out=z.dimension(z.close(square(d),parallel))+
        z.close(2*pp+ll+rr-2*(pl+pr)+2*(d*f+d*h+f*h),parallel);
    // The first spin insertion gives
    // N(L,v)=(P^2-R^2)(e,v)+(e,R)(R,v)-(e,P)(P,v).
    auto single=[&](const product& rr,const product& er,const product& pr) {
        return square(pp-rr)+(2*pp-rr)*square(er)
              +(2*rr-pp)*square(ep)-2*pr*er*ep;
    };
    if (!(z.a==0)) out=out+(1/z.a)*z.close(single(rr,er,pr),parallel);
    if (!(z.b==0)) out=out+(1/z.b)*z.close(single(ll,el,pl),parallel);
    if (!(z.a==0 || z.b==0))
        out=out+(1/(z.a*z.b))*z.close(square(pp*er-pr*ep),parallel);
    return out;
}
} // namespace hepcat::sm_loop::ew_detail
