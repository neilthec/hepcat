// Electroweak two-point sewing. No diagram library, model of reference
// rules or stored self-energy coefficients enter the construction.
#include "higgs_triangle.hpp"
#include "sm_ew.hpp"
#include "sm_ew_radial.hpp"
#include "sm_weak_sewing.hpp"
#include "sewing_model.hpp"
#include "loop_sewing.hpp"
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

ew_inputs model_ew_inputs(const model& sm) {
    const auto values=validation::model_parameters(sm);
    auto get=[&](const std::string& key) {
        const auto it=values.find(key);
        if (it==values.end() || it->second.imag()!=0 || !std::isfinite(it->second.real()))
            throw std::invalid_argument("Missing or nonreal model input "+key);
        return it->second.real();
    };
    auto mass=[&](const char* field) {
        const auto& key=sm.particle(field).mass;
        const auto value=key=="0"?0.L:get(key);
        if (value<0) throw std::invalid_argument("Negative mass "+key);
        return value;
    };
    ew_inputs in;
    in.scale=in.mz=mass("Z");
    in.mw=mass("W+");
    in.mh=mass("h");
    constexpr const char* fields[]={"t","b","c","s","u","d","e","m","l"};
    for (unsigned i=0;i<in.masses.size();++i) in.masses[i]=mass(fields[i]);
    for (const auto& p:sm.variables()) if (p.name=="EE") {
        const auto e=get(sm.algebra().format(p.symbol));
        if (!(e>0 && in.mz>in.mw && in.mw>0 && in.mh>0))
            throw std::invalid_argument("Invalid electroweak model inputs");
        in.alpha=e*e/(4*std::acos(-1.L));
        return in;
    }
    throw std::invalid_argument("Missing model input EE");
}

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
} // namespace

// Arithmetic for the common radial contractions, also found by ADL.
F operator+(F x,F y) {return {x.value+y.value,x.slope+y.slope};}
F operator*(R x,F y) {return {x*y.value,x*y.slope};}
F operator-(F x,F y) {return x+(-1)*y;}

namespace {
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
    bubble(R a,R b,R s,R mu2,bool slopes=true) {
        const R sum=std::sqrt(a)+std::sqrt(b);
        const R diff=std::sqrt(a)-std::sqrt(b);
        const R threshold=sum*sum;
        const bool soft=(a==0 || b==0) && s==a+b && s>0;
        if (s==0 && a==0 && b==0)
            throw std::domain_error("Scaleless bubble has no finite zero-momentum slope");
        if (slopes && s==threshold && a*b!=0)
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
            if (!slopes) continue;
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

std::array<ew_function,4> sewing_detail::bubble_moments(R a,R b,R s,R mu2) {
    const bubble pair(a,b,s,mu2);
    return {pair.B[0],pair.B[1],pair.B[2],pair.A};
}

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
    const R gz=-vertex(sm,p,{"W+","W-","Z"})*in.mw*std::sqrt(2.L);
    same(gz,e*cw/sw);
    const R g=std::hypot(e,gz);
    v=-2/vertex(sm,p,{"W+","W-","h"});
    same(v,2*in.mw/g);
    same(-2/vertex(sm,p,{"Z","Z","h"}),v);
    const R hhh=-vertex(sm,p,{"h","h","h"});
    const R hhhh=-vertex(sm,p,{"h","h","h","h"});
    same(hhh,3*sq(in.mh)/v);
    same(hhhh,hhh/v);
    const vacuum_parameters weak{in.scale,in.alpha,0,in.mz,in.mw};
    struct charged_data { R mass, q, left, right; };
    std::map<std::string,charged_data> charged;
    for (int i=0;i<9;++i) {
        require(in.masses[i]>=0 && std::isfinite(in.masses[i]),"Invalid charged fermion mass");
        const auto f=neutral_current(sm,names[i],in.mz,in.mw);
        charged[names[i]]={in.masses[i],f.charge,f.vector_charge+f.axial_charge,
                           f.vector_charge-f.axial_charge};
        if (in.masses[i])
            same(higgs_fermion_couplings(sm,names[i],in.mh,in.masses[i]).yukawa_over_sm,1);
    }

    // Request the open ends only. Every internal species, flavor partner,
    // loop length and symmetry factor comes from the same tree products
    // used by the higher-point planner. Compile once for all values of s.
    const loop_sewing::planner builder(prepared);
    using Ch=ew_channel;
    using B=boson_product;
    const R w=sq(in.mw),z=sq(in.mz),h=sq(in.mh);
    auto mass=[&](const model_particle& f) {
        return f.mass=="0" ? R(0) : charged.at(f.name).mass;
    };
    auto vector_mass=[&](const model_particle& f) {
        require(f.name=="W+" || f.name=="Z" || f.name=="A.+","Unsupported EW vector");
        return f.name=="W+" ? w : f.name=="Z" ? z : R(0);
    };
    auto prepare=[&](Ch ch,const std::vector<std::string>& ends) {
        const bool single=ends.size()==1;
        auto& out=single ? one : two.at(static_cast<unsigned>(ch));
        builder.for_each_cycle(ends,[&](const loop_sewing::cycle& c) {
            const bool local=c.corners.size()==1;
            require(local || (!single && c.corners.size()==2),"Unexpected EW loop length");
            const R weight=1.L/c.symmetry_divisor;
            const auto& link=c.corners.back().next;
            const auto& a=sm.particle(link);
            const auto& b=sm.particle(c.corners.front().next);
            if (c.closed_fermion) {
                require(a.color==b.color && single==local,"Invalid closed EW matter line");
                const R colors=weight*a.color;
                // The closed-loop sign is already in the spin traces below.
                if (ch==Ch::ww) {
                    // At the first corner W+ meets the down-type particle
                    // and up-type antiparticle, in either traversal direction.
                    const auto& d=link==a.name?a:b;
                    const auto& u=link==a.name?b:a;
                    const R l=sewing_detail::left_vertex(sm,d,u,"W+",weak);
                    same(sewing_detail::left_vertex(sm,u,d,"W-",weak),l);
                    out.fermions.push_back({colors,mass(d),mass(u),l,0,l,0});
                } else {
                    require(a.name==b.name,"Unsupported flavor-changing neutral current");
                    if (ch==Ch::hh) out.fermions.push_back({colors,mass(a)});
                    else if (a.mass=="0") {
                        require(ch==Ch::zz,"Unexpected neutral massless current");
                        const R l=sewing_detail::left_vertex(sm,a,a,"Z",weak);
                        out.fermions.push_back({colors,0,0,l,0,l,0});
                    } else {
                        const auto f=charged.at(a.name);
                        out.fermions.push_back({colors,f.mass,f.mass,
                            ch==Ch::zz?f.left:f.q,ch==Ch::zz?f.right:f.q,
                            ch==Ch::aa?f.q:f.left,ch==Ch::aa?f.q:f.right});
                    }
                }
            } else if (ch==Ch::hh) {
                require(a.name==b.name,"Unsupported mixed Higgs closure");
                if (a.name=="h") {
                    if (local) out.bosons.push_back({B::local_scalar,weight*(single?hhh:hhhh),h});
                    else out.bosons.push_back({B::scalar,weight*sq(hhh),h,h});
                } else {
                    const R m2=vector_mass(a);
                    require(m2!=0,"Expected a massive Higgs coupling");
                    if (local) out.bosons.push_back({B::local_trace,weight*2*m2/(single?v:sq(v)),m2});
                    else out.bosons.push_back({B::trace,weight*sq(2*m2/v),m2,m2});
                }
            } else if (a.name=="h" || b.name=="h") {
                require(ch==Ch::ww || ch==Ch::zz,"Unexpected Higgs coupling");
                if (local) out.bosons.push_back({B::local_scalar,weight*2*(ch==Ch::ww?w:z)/sq(v),h});
                else {
                    const R m2=vector_mass(a.name=="h"?b:a);
                    out.bosons.push_back({B::mixed,weight*sq(2*m2/v),m2,h});
                }
            } else {
                const R ma=vector_mass(a),mb=vector_mass(b);
                const R neutral=ch==Ch::aa?sq(e):ch==Ch::az?e*gz:sq(gz);
                if (local) {
                    // Two orders for the neutral pair. For four charged
                    // ends the two neutral exchanges feed a single order.
                    const R k=ch!=Ch::ww ? 2*neutral :
                              a.name=="W+" ? sq(e)+sq(gz) : 2*(a.name=="Z"?sq(gz):sq(e));
                    out.bosons.push_back({B::local_vector,weight*k,ma});
                } else {
                    require(a.name=="W+" || b.name=="W+","Expected a charged vector link");
                    const R second=a.name=="W+"?mb:ma; // massless link last for the soft limit
                    const R k=ch==Ch::ww ? (second==0?sq(e):sq(gz)) : neutral;
                    out.bosons.push_back({B::vectors,weight*k,w,second});
                }
            }
            return true;
        });
    };
    prepare(Ch::aa,{"A.+","A.-"});
    prepare(Ch::az,{"A.+","Z"});
    prepare(Ch::zz,{"Z","Z"});
    prepare(Ch::ww,{"W+","W-"});
    prepare(Ch::hh,{"h","h"});
    prepare(Ch::hh,{"h"});
}

namespace {
using product=ew_detail::product<R>;
using ew_detail::X;
using ew_detail::Y;
using ew_detail::S;
using ew_detail::EL;
F angular_average(F f) {
    // 1/(4-2 eps) on a one-link integral.
    auto u=.25L*f;
    u.value.finite+=f.value.uv/8;
    u.slope.finite+=f.slope.uv/8;
    return u;
}

// After the shift L=q-xP the only radial moments needed are 1 and
// (e,q)^2. Closing a single link instead uses (e,q)^2 -> -mass^2/D.
struct numeric_rules {
    using coefficient=R;
    using term=F;
    static constexpr R half=.5L;
    F dimension(F f) const {return dim(f);}
    F times(F f) const {return times_s(s,f);}
    F average(F f) const {return angular_average(f);}
    R a,b,s;
    F left,right;
    bubble t;
    numeric_rules(R a,R b,R s,R mu2,bool slopes=true)
        :a(a),b(b),s(s),left(tad(a,mu2)),right(tad(b,mu2)),t(a,b,s,mu2,slopes) {}
};
using closure=ew_detail::radial<numeric_rules>;
using dyadic=ew_detail::radial<numeric_rules,true>;

const auto x=product::symbol(X),y=product::symbol(Y),pp=0-product::symbol(S);
const auto el=product::symbol(EL);

} // namespace

ew_self_energy electroweak::boson(ew_channel channel,R s,T* dyad) const {
    const R mu2=sq(in.scale);
    using B=boson_product;
    ew_self_energy result{};
    for (const auto& term:two.at(static_cast<unsigned>(channel)).bosons) {
        const auto [kind,k,a,b]=term;
        F across{},along{};
        switch (kind) {
        case B::local_scalar:
            across=tad(a,mu2);
            if (channel!=ew_channel::hh) along=across;
            break;
        case B::local_trace: {
            const auto f=tad(a,mu2);
            across=dim(f)-f;
            break;
        }
        case B::local_vector: {
            // Trace minus the projection on the external dyad, averaged
            // over the radial angle. A scaleless photon closure vanishes.
            const auto f=tad(a,mu2);
            across=along=local_pair[0]*(dim(f)-f)+local_pair[1]*(f-angular_average(f));
            break;
        }
        case B::scalar:
            across=bubble(a,b,s,mu2).B[0];
            break;
        case B::trace: {
            // Two scalar ends measure the trace of the two spin sums.
            const closure pair(a,b,s,mu2);
            const auto ll=x-a,rr=y-b,lr=.5L*(pp-ll-rr);
            across=dim(pair.t.B[0])+pair.close((1/a)*ll+(1/b)*rr
                                               +(1/(a*b))*square(lr),false);
            break;
        }
        case B::mixed: {
            // A value-only insertion is well-defined even when the
            // derivative has a threshold singularity.
            const closure pair(a,b,s,mu2,dyad==nullptr);
            const auto contraction=1+(1/a)*square(el);
            across=pair.close(contraction,false);
            along=pair.close(contraction,true);
            if (dyad) *dyad=*dyad+(loop*k)*dyadic(pair).close(contraction,false).value;
            break;
        }
        case B::vectors: {
            const closure pair(a,b,s,mu2,dyad==nullptr);
            across=cyclic(pair,false);
            along=cyclic(pair,true);
            if (dyad) *dyad=*dyad+(loop*k)*cyclic(dyadic(pair),false).value;
            break;
        }
        }
        result.transverse=result.transverse+k*across;
        result.parallel=result.parallel+k*along;
    }
    return {loop*result.transverse,loop*result.parallel};
}

T electroweak::one_point(ew_sector which) const {
    require(which>=ew_sector::bosons && which<=ew_sector::full,"Invalid EW sector");
    T t{};
    const R mu2=sq(in.scale);
    if (which!=ew_sector::fermions) for (const auto& term:one.bosons) {
        const auto f=tad(term.a,mu2);
        t=t+term.coefficient*(term.contraction==boson_product::local_trace ? dim(f)-f : f).value;
    }
    if (which!=ew_sector::bosons) for (const auto& term:one.fermions) {
        const R a=sq(term.m);
        t=t-(4*term.colors*a/v)*tad(a,mu2).value;
    }
    return loop*t;
}

ew_projection electroweak::fermion_values(ew_channel channel,R s) const {
    require(std::isfinite(s),"Nonfinite invariant");
    require(channel>=ew_channel::aa && channel<=ew_channel::hh,"Invalid EW channel");
    const auto x=fermion(channel,s,false);
    return {x.transverse.value,x.parallel.value};
}

ew_self_energy electroweak::fermion(ew_channel channel,R s,bool slopes,T* dyad) const {
    const R mu2=sq(in.scale);
    ew_self_energy out{};
    // Project the actual two-component spin closures onto a null dyad
    // and an equal-end mass product. Polarization of the quadratic trace
    // supplies an ordered mixed pair, with no second AZ copy.
    auto pair=[&](R m,R n,R nc,R l,R r,R l2,R r2) {
        const R a=m*m,b=n*n,weight=nc*sq(e)*loop;
        auto trace=[&](bool mass) {
            using sewing_detail::weak_trace;
            return weight*.25L*(weak_trace(l+l2,r+r2,mass)-weak_trace(l-l2,r-r2,mass));
        };
        const R k=trace(false),u=trace(true);
        if (!a && !b && !s) {
            // The scaleless slope is zero only after identifying both poles.
            out.transverse.slope=out.transverse.slope+T{k/6,-k/6,0};
            if (dyad) *dyad=*dyad+T{k/6,-k/6,0};
            return;
        }
        const auto t=bubble(a,b,s,mu2,slopes);
        // Combine equal-mass links on the spinor ends before integration.
        // The difference of the two traces factors into the differences
        // of left and right couplings. A vector end then vanishes exactly.
        const F along=m==n ? (-2*weight*a*(l-r)*(l2-r2))*t.B[0] :
            (u*m*n)*t.B[0]-(k/2)*(a*t.B[0]+(b-a)*t.B[1]);
        if (dyad) *dyad=*dyad+k*(t.B[1]-t.B[2]).value;
        out.parallel=out.parallel+along;
        out.transverse=out.transverse+along+k*times_s(s,t.B[1]-t.B[2]);
    };
    for (const auto& term:two.at(static_cast<unsigned>(channel)).fermions) {
        const auto [nc,m,n,l,r,l2,r2]=term;
        const R a=m*m;
        if (channel==ew_channel::hh) {
            // Close like and unlike ends: m^2 + (L,L+P) in physical
            // signature. Preserve both terms cancelling one pole.
            if (!a) continue;
            // The derivative of B alone diverges at threshold, whereas
            // (4a-s)B has a finite derivative there.
            F f{};
            if (s==4*a) f.value={1,0,2+std::log(mu2/a)};
            else f=bubble(a,a,s,mu2,slopes).B[0];
            out.transverse=out.transverse-(2*nc*sq(m/v)*loop)*
                (2*tad(a,mu2)+(4*a)*f-times_s(s,f));
        } else pair(m,n,nc,l,r,l2,r2);
    }
    return out;
}

ew_vector_coefficients electroweak::vector_coefficients(ew_channel channel,R s,ew_sector which) const {
    require(std::isfinite(s),"Nonfinite invariant");
    require(channel>=ew_channel::aa && channel<=ew_channel::ww,"Expected two vector ends");
    require(which>=ew_sector::bosons && which<=ew_sector::full,"Invalid EW sector");
    ew_vector_coefficients c{};
    if (which!=ew_sector::fermions)
        c.transverse=boson(channel,s,&c.dyad).transverse.value;
    if (which!=ew_sector::bosons)
        c.transverse=c.transverse+fermion(channel,s,false,&c.dyad).transverse.value;
    return c;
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
    if (which!=ew_sector::bosons) {
        for (const auto& term:two.at(static_cast<unsigned>(ew_channel::aa)).fermions) {
            if (term.m) continue;
            const R f=term.colors*sq(term.l)*sq(e)*loop*2/3;
            d.charge=d.charge+T{0,f,f*(std::log(sq(in.scale)/z)+5.L/3)};
        }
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
