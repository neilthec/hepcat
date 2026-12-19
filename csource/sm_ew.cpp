// Electroweak two-point sewing. No diagram library, model of reference
// rules or stored self-energy coefficients enter the construction.
#include "higgs_triangle.hpp"
#include "sm_ew.hpp"
#include "sm_weak_sewing.hpp"
#include "sewing_model.hpp"
#include "validation_numeric.hpp"
#include "higgs_zgamma_fermion.hpp"
#include "higgs_top.hpp"
#include <algorithm>
#include <cmath>
#include <map>
#include <limits>
#include <stdexcept>
#include <string>

namespace hepcat::sm_loop {
namespace {
using R=long double;
using C=std::complex<R>;
using F=ew_function;
using T=ew_term;
constexpr R pi=3.141592653589793238462643383279502884L;
constexpr R loop=1/(16*pi*pi);
void require(bool b,const char* text) {
    if (!b) throw std::invalid_argument(text);
}
T operator+(T x,T y) {return {x.uv+y.uv,x.ir+y.ir,x.finite+y.finite};}
T operator*(R x,T y) {return {x*y.uv,x*y.ir,x*y.finite};}
T operator-(T x,T y) {return x+(-1)*y;}
F operator+(F x,F y) {return {x.value+y.value,x.slope+y.slope};}
F operator*(R x,F y) {return {x*y.value,x*y.slope};}
F operator-(F x,F y) {return x+(-1)*y;}
T real_part(T x) {return {x.uv,x.ir,x.finite.real()};}
// A closed metric contraction is D=4-2 eps. The evanescent part
// must act before the UV and IR coefficients are removed.
F dim(F f) {
    F r=4*f;
    r.value.finite-=2*(f.value.uv+f.value.ir);
    r.slope.finite-=2*(f.slope.uv+f.slope.ir);
    return r;
}
F times_s(R s,F f) {return {s*f.value,f.value+s*f.slope};}
F tad(R a,R scale2) {
    return a ? F{{a,0,a*(1+std::log(scale2/a))},{}} : F{};
}
R sq(R x) {return x*x;}

// Integrate x^n log|x-r| and the principal part of
// x^n (1-x)/(x-r). Using the roots avoids sampling a branch point.
struct root {
    C r;
    C k(unsigned n) const {
        // Integral of x^n/(x-r), real principal value on the interval.
        if (std::abs(r)>1.5L) {
            C p=-1.L/r,sum{};
            for (unsigned i=0;i<160;++i) {
                sum+=p/R(n+i+1);
                p/=r;
                if (std::abs(p)<std::numeric_limits<R>::epsilon()*std::abs(sum)) break;
            }
            return sum;
        }
        if (r==C(0) && n) return 1.L/R(n);
        C z=std::log(1.L-r)-std::log(-r);
        if (r.imag()==0) z=z.real();
        for (unsigned j=1;j<=n;++j) z=1.L/R(j)+r*z;
        return z;
    }
    R log_moment(unsigned n) const {
        if (r==C(1)) {
            R h=0;
            for (unsigned j=1;j<=n+1;++j) h+=1.L/j;
            return -h/(n+1);
        }
        return (std::log(std::abs(1.L-r))-k(n+1).real())/(n+1);
    }
    C derivative(unsigned n) const {
        if (r==C(1)) return -1.L/(n+2);
        return k(n+1)-k(n+2);
    }
};

// B[n] = int_0^1 x^n (Delta_UV+log(mu^2/(X-i0))) dx.
// X=(1-x)a+x b-s x(1-x). Also retain the derivative and the
// first tadpole moment. The same integrals serve every open pairing.
struct bubble {
    F B[3], A;
    bubble(R a,R b,R s,R mu2) {
        const R sum=std::sqrt(a)+std::sqrt(b);
        const R diff=std::sqrt(a)-std::sqrt(b);
        const R threshold=sum*sum;
        const bool soft=(a==0 || b==0) && s==a+b && s>0;
        if (s==0 && a==0 && b==0)
            throw std::domain_error("Scaleless bubble has no finite zero-momentum slope");
        if (s==threshold && a*b!=0)
            throw std::domain_error("Undefined slope at the two-mass branch point");
        const R disc=(s-threshold)*(s-diff*diff);
        const R h=b-a-s;
        const C d=std::sqrt(C(disc));
        const C q=-.5L*(h+(h<0?-d:d));
        root first{},second{};
        if (s!=0) {
            first.r=q/s; second.r=q==C{}?C{}:a/q;
            if (!a || !b) {
                first.r=!a ? 0.L : 1.L;
                second.r=!a ? (s-b)/s : a/s;
            }
        } else if (a!=b) first.r=-a/(b-a);
        for (unsigned n=0;n<=2;++n) {
            auto& f=B[n];
            const R weight=1.L/(n+1);
            f.value.uv=weight;
            if (s==0 && a==b) {
                f.value.finite=weight*std::log(mu2/a);
                f.slope.finite=1.L/((n+2)*(n+3)*a);
                continue;
            }
            if (s==0) {
                f.value.finite=weight*std::log(mu2/std::abs(h))-first.log_moment(n);
                f.slope.finite=first.derivative(n)/h;
                continue;
            }
            const R delta=weight*std::log(mu2/std::abs(s))-first.log_moment(n)-second.log_moment(n);
            R imag=0,dimag=0;
            if (s>threshold) {
                const R l=std::min(first.r.real(),second.r.real());
                const R u=std::max(first.r.real(),second.r.real());
                imag=pi*weight*(std::pow(u,int(n+1))-std::pow(l,int(n+1)));
                dimag=pi*(std::pow(l,int(n+1))*(1-l)+std::pow(u,int(n+1))*(1-u))/d.real();
            }
            f.value.finite={delta,imag};
            if (soft) {
                // At the charged pole X=w*x^2 (or w*(1-x)^2).
                // Integrate at nonzero epsilon BEFORE expanding.
                if (!a && n) f.slope.finite=1.L/(s*n*(n+1));
                else {
                    R harmonic=1;
                    if (!b) for (unsigned i=2;i<=n+1;++i) harmonic+=1.L/i;
                    f.slope={0,-.5L/s,(-harmonic-.5L*std::log(mu2/s))/s};
                }
            } else if (!b && a && std::abs(s-a)<.25L*a) {
                // X=(1-x)(a-s x). Cancel 1-x analytically before the
                // two roots coincide. At the pole use the IR branch above.
                const R r=a/s;
                R k=std::log(std::abs(s-a)/a);
                for (unsigned j=1;j<=n+1;++j) k=1.L/j+r*k;
                f.slope.finite={-k/s,s>a ? pi*std::pow(r,int(n+1))/s : 0.L};
            } else if (std::abs(d)<1.e-5L*std::abs(h) && s<a+b && a*b>0) {
                // Nearly repeated roots outside the integration interval
                // at a pseudothreshold. Integrate the smooth derivative.
                R slope=0;
                detail_slope(a,b,s,n,slope);
                f.slope.finite=slope;
            } else {
                const C v=(first.derivative(n)-second.derivative(n))/(s*(first.r-second.r));
                f.slope.finite={v.real(),dimag};
            }
        }
        // int A0(X) and its derivative. Retain the constant in A0.
        A.value=a*B[0].value+(b-a-s)*B[1].value+s*B[2].value;
        A.value.finite+=(a+b)/2-s/6;
        A.slope=B[2].value-B[1].value;
    }
    static void detail_slope(R a,R b,R s,unsigned n,R& result);
};
void bubble::detail_slope(R a,R b,R s,unsigned n,R& result) {
    detail::quadrature(96,[&](R x,R w) {
        result+=w*std::pow(x,int(n+1))*(1-x)/((1-x)*a+x*b-s*x*(1-x));
    });
}

R vertex(const model& sm,const validation::parameters& p,const std::vector<std::string>& names) {
    for (const auto& row:sm.vertices()) if (row.legs==names && !row.pending_constructive_derivation) {
        const auto c=validation::evaluate_scalar(sm.algebra(),row.factor,p);
        require(c.imag()==0 && std::isfinite(c.real()),"Expected a real minimal coupling");
        return c.real();
    }
    throw std::invalid_argument("Missing minimal electroweak interaction");
}
constexpr const char* names[]={"t","b","c","s","u","d","e","m","l"};
} // namespace

electroweak::electroweak(const model& sm,ew_inputs inputs):in(inputs) {
    require(!sm.is_feynman() && !sm.has_sewing_flags(),"Use elementary HEPCAT amplitudes");
    for (auto m:{in.mw,in.mz,in.mh,in.scale,in.alpha})
        require(m>0 && std::isfinite(m),"Invalid EW scale or coupling");
    require(in.mw<in.mz,"Expected MW < MZ");
    const auto prepared=make_sewing_model(sm);
    const auto& open=prepared.blocks.open_contacts;
    require(open.count({"A.+","A.-","W+","W-"}) &&
            open.at({"A.+","W+","W-","Z"})==open.at({"A.-","W+","W-","Z"}),
            "Inconsistent open photon pairings");
    // Normalize the two open orders just as in the Higgs calculation.
    // One charged ordering contributes (a,b)I-a tensor b. The massive
    // neutral corner strips a different normalization from the photon.
    const auto& aa=open.at({"A.+","A.-","W+","W-"});
    const auto& az=open.at({"A.+","W+","W-","Z"});
    require(2*aa[0]==-az[0] && 2*(aa[1]+aa[2])==-az[1]-az[2],
            "Inconsistent regular terms from the two neutral sewings");
    const mpq_class crossed=aa[1]+aa[2];
    local_pair={2*aa[0].get_d(),2*crossed.get_d()};
    cw=in.mw/in.mz;
    sw=std::sqrt((1-cw)*(1+cw));
    const R ee=std::sqrt(4*pi*in.alpha);
    const auto p=validation::model_parameters(sm,{{"EE",ee},{"SW",sw},{"MW",in.mw},{"Mh",in.mh}});
    auto same=[](R a,R b) {
        require(std::abs(a-b)<1.e-10L*std::abs(b),"Not a minimal one-doublet coupling");
    };
    e=vertex(sm,p,{"W+","W-","A.+"})*in.mw/std::sqrt(2.L);
    same(e,ee);
    same(vertex(sm,p,{"W+","W-","A.-"})*in.mw/std::sqrt(2.L),ee);
    gz=-vertex(sm,p,{"W+","W-","Z"})*in.mw*std::sqrt(2.L);
    same(gz,e*cw/sw);
    g=std::hypot(e,gz);
    v=-2/vertex(sm,p,{"W+","W-","h"});
    same(v,2*in.mw/g);
    same(-2/vertex(sm,p,{"Z","Z","h"}),v);
    hhh=-vertex(sm,p,{"h","h","h"});
    hhhh=-vertex(sm,p,{"h","h","h","h"});
    same(hhh,3*sq(in.mh)/v);
    same(hhhh,hhh/v);
    const vacuum_parameters weak{in.scale,in.alpha,0,in.mz,in.mw};
    const char* neutrino[]={"ne","nm","nl"};
    for (int i=0;i<6;++i) {
        const auto& d=sm.particle(names[i<3?2*i+1:i+3]);
        const auto& u=sm.particle(i<3?names[2*i]:neutrino[i-3]);
        charged[i]=sewing_detail::left_vertex(sm,d,u,"W+",weak);
        same(sewing_detail::left_vertex(sm,u,d,"W-",weak),charged[i]);
        if (i>=3) neutral[i-3]=sewing_detail::left_vertex(sm,u,u,"Z",weak);
    }
    for (int i=0;i<9;++i) {
        require(in.masses[i]>=0 && std::isfinite(in.masses[i]),"Invalid charged fermion mass");
        const auto f=neutral_current(sm,names[i],in.mz,in.mw);
        charge[i]=f.charge; vector_z[i]=f.vector_charge; axial_z[i]=f.axial_charge;
        if (in.masses[i])
            same(higgs_fermion_couplings(sm,names[i],in.mh,in.masses[i]).yukawa_over_sm,1);
    }
}

namespace {
// Scalar products mean half the trace against the adjugate. P+L+R=0.
// X and Y are the two radial denominators. Keeping them as variables
// preserves the one-link and local remainders of the contractions.
enum slot { X,Y,S,EP,EL,nslots }; // S=s, EP=(e,P), EL=(e,L), (e,e)=1
using power=std::array<int,nslots>;
struct product {
    std::map<power,R> terms;
    product(R c=0) { if (c) terms[{}]=c; }
    static product symbol(slot i) {
        power p{}; p[i]=1;
        product a; a.terms[p]=1; return a;
    }
    friend product operator+(product a,const product& b) {
        for (const auto& [p,c]:b.terms) a.terms[p]+=c;
        return a;
    }
    friend product operator*(const product& a,const product& b) {
        product out;
        for (const auto& [p,c]:a.terms) for (const auto& [q,d]:b.terms) {
            power r{};
            for (int i=0;i<nslots;++i) r[i]=p[i]+q[i];
            out.terms[r]+=c*d;
        }
        return out;
    }
    friend product operator-(const product& a,const product& b) {return a+(-1)*b;}
};
product square(const product& p) { return p*p; }
F average(F f) {
    // 1/(4-2 eps) on a one-link integral.
    auto u=.25L*f;
    u.value.finite+=f.value.uv/8;
    u.slope.finite+=f.slope.uv/8;
    return u;
}

// After the shift L=q-xP the only radial moments needed are 1 and
// (e,q)^2. Closing a single link instead uses (e,q)^2 -> -mass^2/D.
struct closure {
    R a,b,s;
    F left,right;
    bubble t;
    closure(R a,R b,R s,R mu2):a(a),b(b),s(s),left(tad(a,mu2)),right(tad(b,mu2)),
                                 t(a,b,s,mu2) {}
    F moment(power n,bool parallel) const {
        const int k=n[EL],r=n[EP];
        if (n[X] && n[Y]) return {}; // no scale survives
        if (!parallel && r) return {};
        require(!((k+r)!=0 && (k+r)!=2),"Expected a pair of external ends");
        auto pp=[&](F f){return parallel ? (-1)*times_s(s,f) : F{};};
        F f;
        if (!n[X] && !n[Y]) {
            if (k==2) f=(-.5L)*t.A+pp(t.B[2]);
            else if (k==1) f=(-1)*pp(t.B[1]);
            else f=r ? pp(t.B[0]) : t.B[0];
        } else {
            const bool x=n[X]!=0;
            f=(-1)*(x ? right : left);
            const int degree=n[X]+n[Y];
            require(degree==1 || (degree==2 && k==0),"Unexpected pinched moment");
            if (degree==2) f=(x?a-b:b-a)*f-times_s(s,f);
            if (k==2) f=(x ? pp(f) : F{})-(x?b:a)*average(f);
            else if (k==1) f=x ? (-1)*pp(f) : F{};
            else if (r) f=pp(f);
        }
        for (int i=0;i<n[S];++i) f=times_s(s,f);
        return f;
    }
    F close(const product& p,bool parallel) const {
        F f{};
        for (const auto& [n,c]:p.terms) if (c) f=f+c*moment(n,parallel);
        return f;
    }
};

const auto x=product::symbol(X),y=product::symbol(Y),pp=0-product::symbol(S);
const auto ep=product::symbol(EP),el=product::symbol(EL),er=0-ep-el;

// Sew two cyclic products of three open dyads. On the pole the two
// symmetric spin indices retain the traceless part of the matrix in
// its rest frame. After reducing the determinant there, this acts on
// a test dyad u as u-L(L,u)/m^2. Rotation to the radial contour changes
// the minus to a plus. For the photon use the open tree pairing itself.
// No polarization state is assigned to a loop momentum.
F cyclic(const closure& z,bool parallel) {
    const auto ll=x-z.a,rr=y-z.b;
    const auto pl=.5L*(rr-ll-pp),pr=0-pp-pl;
    // N(u,v)=(e,L-R)(u,v)+(e,u)(P-L,v)+(e,v)(R-P,u).
    const auto d=el-er,f=ep-el,h=er-ep;
    auto out=dim(z.close(square(d),parallel))+
        z.close(2*pp+ll+rr-2*(pl+pr)+2*(d*f+d*h+f*h),parallel);
    // The first spin insertion gives
    // N(L,v)=(P^2-R^2)(e,v)+(e,R)(R,v)-(e,P)(P,v).
    auto single=[&](const product& rr,const product& er,const product& pr) {
        return square(pp-rr)+(2*pp-rr)*square(er)
              +(2*rr-pp)*square(ep)-2*pr*er*ep;
    };
    if (z.a) out=out+(1/z.a)*z.close(single(rr,er,pr),parallel);
    if (z.b) out=out+(1/z.b)*z.close(single(ll,el,pl),parallel);
    if (z.a && z.b)
        out=out+(1/(z.a*z.b))*z.close(square(pp*er-pr*ep),parallel);
    return out;
}
} // namespace

ew_self_energy electroweak::boson(ew_channel channel,R s) const {
    const R w=sq(in.mw),z=sq(in.mz),h=sq(in.mh),mu2=sq(in.scale);
    ew_self_energy result{};
    if (channel==ew_channel::hh) {
        auto f=.5L*sq(hhh)*bubble(h,h,s,mu2).B[0]+(.5L*hhhh)*tad(h,mu2);
        for (const R a:{w,w,z}) {
            const closure pair(a,a,s,mu2);
            const auto ll=x-a,rr=y-a,lr=.5L*(pp-ll-rr);
            // Two scalar ends measure the trace of the two spin sums.
            const auto both=dim(pair.t.B[0])+pair.close((1/a)*(ll+rr)
                                              +(1/sq(a))*square(lr),false);
            f=f+(.5L*sq(2*a/v))*both+(a/sq(v))*(dim(pair.left)-pair.left);
        }
        result.transverse=loop*f;
        return result;
    }
    auto join=[&](R a,R b,R weight) {
        const closure pair(a,b,s,mu2);
        // Each end contributes one ordering of the local open pair.
        // Trace minus the projection on e, averaged over the radial angle.
        auto local=[&](F f){
            return local_pair[0]*(dim(f)-f)+local_pair[1]*(f-average(f));
        };
        const auto contact=local(pair.left)+local(pair.right);
        for (bool along:{false,true}) {
            auto& r=along?result.parallel:result.transverse;
            r=r+weight*(cyclic(pair,along)+contact);
        }
    };
    if (channel==ew_channel::ww) {
        join(w,z,sq(gz));
        join(w,0,sq(e));
    } else join(w,w,channel==ew_channel::aa?sq(e):channel==ew_channel::az?e*gz:sq(gz));
    if (channel==ew_channel::ww || channel==ew_channel::zz) {
        const R a=channel==ew_channel::ww?w:z;
        const closure pair(a,h,s,mu2);
        for (bool along:{false,true}) {
            auto& r=along?result.parallel:result.transverse;
            r=r+sq(2*a/v)*pair.close(1+(1/a)*square(el),along)+(a/sq(v))*pair.right;
        }
    }
    return {loop*result.transverse,loop*result.parallel};
}

T electroweak::one_point(ew_sector which) const {
    require(which>=ew_sector::bosons && which<=ew_sector::full,"Invalid EW sector");
    T t{};
    const R mu2=sq(in.scale),h=sq(in.mh),w=sq(in.mw),z=sq(in.mz);
    if (which!=ew_sector::fermions) {
        t=(hhh/2)*tad(h,mu2).value;
        for (R a:{w,w,z}) {
            const auto f=tad(a,mu2);
            t=t+(a/v)*(dim(f)-f).value;
        }
    }
    if (which!=ew_sector::bosons) for (int i=0;i<9;++i) {
        const R a=sq(in.masses[i]);
        t=t-((i<6?12:4)*a/v)*tad(a,mu2).value;
    }
    return loop*t;
}

ew_self_energy electroweak::fermion(ew_channel channel,R s) const {
    const R mu2=sq(in.scale);
    ew_self_energy out{};
    // Project the actual two-component spin closures onto a null dyad
    // and an equal-end mass product. Polarization of the quadratic trace
    // supplies an ordered mixed pair, with no second AZ copy.
    auto pair=[&](R m,R n,int nc,R l,R r,R l2,R r2) {
        const R a=m*m,b=n*n,weight=nc*sq(e)*loop;
        auto trace=[&](bool mass) {
            using sewing_detail::weak_trace;
            return weight*.25L*(weak_trace(l+l2,r+r2,mass)-weak_trace(l-l2,r-r2,mass));
        };
        const R k=trace(false),u=trace(true);
        if (!a && !b && !s) {
            // The scaleless slope is zero only after identifying both poles.
            out.transverse.slope=out.transverse.slope+T{k/6,-k/6,0};
            return;
        }
        const auto t=bubble(a,b,s,mu2);
        const F along=(u*m*n)*t.B[0]-(k/2)*(a*t.B[0]+(b-a)*t.B[1]);
        out.parallel=out.parallel+along;
        out.transverse=out.transverse+along+k*times_s(s,t.B[1]-t.B[2]);
    };
    if (channel==ew_channel::ww) {
        for (int i=0;i<6;++i)
            pair(in.masses[i<3?2*i+1:i+3],i<3?in.masses[2*i]:0,i<3?3:1,
                 charged[i],0,charged[i],0);
        return out;
    }
    if (channel==ew_channel::zz)
        for (R l:neutral) pair(0,0,1,l,0,l,0);
    for (int i=0;i<9;++i) {
        const int nc=i<6?3:1;
        const R m=in.masses[i],a=m*m;
        if (channel==ew_channel::hh) {
            // Close like and unlike ends: m^2 + (L,L+P) in physical
            // signature. Preserve both terms cancelling one pole.
            if (!a) continue;
            // The derivative of B alone diverges at threshold, whereas
            // (4a-s)B has a finite derivative there.
            F f{};
            if (s==4*a) f.value={1,0,2+std::log(mu2/a)};
            else f=bubble(a,a,s,mu2).B[0];
            out.transverse=out.transverse-(2*nc*sq(m/v)*loop)*
                (2*tad(a,mu2)+(4*a)*f-times_s(s,f));
        } else {
            const R q=charge[i],l=vector_z[i]+axial_z[i],r=vector_z[i]-axial_z[i];
            const bool z1=channel==ew_channel::zz,z2=channel!=ew_channel::aa;
            pair(m,m,nc,z1?l:q,z1?r:q,z2?l:q,z2?r:q);
        }
    }
    return out;
}

ew_self_energy electroweak::self_energy(ew_channel channel,R s,ew_sector which) const {
    require(std::isfinite(s),"Nonfinite invariant");
    require(channel>=ew_channel::aa && channel<=ew_channel::hh,"Invalid two-point channel");
    require(which>=ew_sector::bosons && which<=ew_sector::full,"Invalid EW sector");
    if (which==ew_sector::bosons) return boson(channel,s);
    if (which==ew_sector::fermions) return fermion(channel,s);
    auto a=boson(channel,s),b=fermion(channel,s);
    return {a.transverse+b.transverse,a.parallel+b.parallel};
}

ew_constants electroweak::on_shell(ew_sector which) const {
    // Determine subtractions from zeros, unit residues and no mixing
    // at either neutral pole. Keep absorptive parts in the amplitude.
    const R w=sq(in.mw),z=sq(in.mz),h=sq(in.mh);
    auto at=[&](ew_channel c,R p){return self_energy(c,p,which).transverse;};
    const auto W=at(ew_channel::ww,w),Z=at(ew_channel::zz,z),H=at(ew_channel::hh,h);
    ew_constants d;
    d.tadpole=(-1)*one_point(which);
    d.mw2=real_part(W.value); d.mz2=real_part(Z.value); d.mh2=real_part(H.value);
    d.ww=(-1)*real_part(W.slope); d.zz=(-1)*real_part(Z.slope); d.hh=(-1)*real_part(H.slope);
    d.aa=(-1)*real_part(at(ew_channel::aa,0).slope);
    d.za=(2/z)*real_part(at(ew_channel::az,0).value);
    d.az=(-2/z)*real_part(at(ew_channel::az,z).value);
    d.cosine=.5L*((1/w)*d.mw2-(1/z)*d.mz2);
    d.sine=(-sq(cw/sw))*d.cosine;
    d.charge=(-.5L)*d.aa+(sw/(2*cw))*d.za;
    // For massless charged species a Thomson charge is undefined.
    // Trade just those zero-momentum slopes for Re Pi(MZ^2).
    if (which!=ew_sector::bosons) for (int i=0;i<9;++i) if (!in.masses[i]) {
        const R f=(i<6?3:1)*sq(charge[i])*sq(e)*loop*2/3;
        d.charge=d.charge+T{0,f,f*(std::log(sq(in.scale)/z)+5.L/3)};
    }
    d.weak=d.charge-d.sine;
    d.isospin_y=d.charge-d.cosine;
    d.vev=(.5L/w)*d.mw2-d.weak;
    d.quartic=(1/h)*d.mh2-2*d.vev+(1/(v*h))*d.tadpole;
    return d;
}

F electroweak::renormalized(ew_channel channel,R s,ew_sector which) const {
    F f=self_energy(channel,s,which).transverse;
    const auto d=on_shell(which);
    auto shift=[&](R pole,T mass,T field) {
        f.value=f.value-mass+(s-pole)*field;
        f.slope=f.slope+field;
    };
    switch(channel) {
        case ew_channel::ww: shift(sq(in.mw),d.mw2,d.ww); break;
        case ew_channel::zz: shift(sq(in.mz),d.mz2,d.zz); break;
        case ew_channel::hh: shift(sq(in.mh),d.mh2,d.hh); break;
        case ew_channel::aa: shift(0,{},d.aa); break;
        case ew_channel::az:
            shift(0,{},.5L*d.az);
            shift(sq(in.mz),{},.5L*d.za);
            break;
    }
    return f;
}
} // namespace hepcat::sm_loop
