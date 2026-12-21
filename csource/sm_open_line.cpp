#include "sm_open_line.hpp"
#include "sm_pair_vertex.hpp"
#include "sm_triangle.hpp"
#include "loop_sewing.hpp"
#include "sm_symbolic_inputs.hpp"
#include "sm_current.hpp"
#include "sm_real_pair.hpp"
#include "sm_real_transition.hpp"
#include "loop_integral.hpp"
#include <algorithm>
#include <cmath>
#include <map>
#include <stdexcept>

namespace hepcat::sm_loop {
namespace {
using R=long double;
using C=std::complex<R>;
const R pi=std::acos(-1.L);
void require(bool ok,const char* why) {
    if (!ok) throw std::invalid_argument(why);
}

// Alternating two-component matrices. Order left momentum q, insertion
// a, right momentum p. At most one a. If it disappears, (p,a)=(q,a)
// has been stripped. Moving p through the chiral difference costs a sign.
struct ends {
    Algebra& a;
    Id m,M,c;
    int eta;
    using word=std::string;
    using pair=std::array<Id,2>; // no insertion left, one insertion left
    pair scale(Id x,pair v) const { return {a.mul({x,v[0]}),a.mul({x,v[1]})}; }
    pair add(pair x,pair y) const { return {a.add({x[0],y[0]}),a.add({x[1],y[1]})}; }
    pair reduce(word w) const {
        const Id one=a.integer(1),zero=a.integer(0);
        if (w.empty()) return {one,zero};
        if (w.front()=='q') return scale(m,reduce(w.substr(1)));
        if (w.back()=='p') return scale(a.mul({M,a.integer(eta)}),reduce(w.substr(0,w.size()-1)));
        if (w=="a") return {zero,one};
        for (unsigned i=1;i<w.size();++i) {
            const char x=w[i-1],y=w[i];
            if (x=='q' || y=='p') continue;
            auto v=w;
            v.erase(i-1,2);
            if (x==y) throw std::logic_error("Repeated current insertion");
            const Id dot=x=='a'||y=='a'?one:c;
            std::swap(w[i-1],w[i]);
            return add(scale(a.mul({a.integer(2),dot}),reduce(v)),scale(a.integer(-1),reduce(w)));
        }
        throw std::logic_error("Unreduced open spin product");
    }
    // b w b summed over the two ends of a link. Pull the first
    // insertion past b until the remaining closed trace gives D.
    pair sandwich(word w,int dim,word prefix={}) const {
        if (w.empty()) return scale(a.integer(dim),reduce(prefix));
        const auto tail=w.substr(1);
        return add(scale(a.integer(2),reduce(prefix+tail+w.front())),
                   scale(a.integer(-1),sandwich(tail,dim,prefix+w.front())));
    }
};

// k = ell + t R, R=(1-u)p+u q. Take the even part under u <-> 1-u.
// Average R w R by R^2=b, R a R = 2(R,a)R-b a. The coefficient
// multiplying ell^2 is obtained by contracting the two links in turn.
struct builder {
    Algebra& a;
    std::vector<std::string> masses;
    Id m,M,c,zero;
    amp_expression expr(Id v) const { return {a,a.factorSum(v),masses}; }
    open_series empty() const {return {expr(zero),expr(zero),expr(zero),expr(zero)};}
    open_series massive(bool scalar,int eta,bool derivative=false) const {
        ends e{a,m,M,c,eta};
        const std::string w=scalar?"":"a";
        const unsigned i=scalar||derivative?0:1;
        const Id two=a.integer(2),minus=a.integer(-1),half=a.exact(mpq_class(1,2));
        const Id at4=e.sandwich(w,4)[scalar?0:1],at3=e.sandwich(w,3)[scalar?0:1];
        const Id deriv=a.add({at4,a.mul({minus,at3})});
        const Id n0=a.mul({a.integer(4),c,e.reduce(w)[i]});
        const Id j=a.atom("LoopJ0"),jl=a.atom("LoopJLog"),l=a.atom("LoopLog");
        const Id lm=a.atom("LoopMassLog");
        // R=(1-u)p+u q. The asymmetry of the denominator requires
        // a first moment when the two masses are different.
        const Id jq=m==M?a.mul({half,j}):a.atom("LoopJ1");
        const Id jp=m==M?jq:a.add({j,a.mul({minus,jq})});
        auto n1=e.scale(zero,e.reduce(w));
        for (char r:{'p','q'}) {
            const auto term=e.add(e.reduce(w+r+'q'),e.reduce("p"+std::string(1,r)+w));
            n1=e.add(n1,e.scale(a.mul({a.integer(-2),r=='p'?jp:jq}),term));
        }
        const Id quadratic=scalar?at4:a.add({
            a.mul({two,jp,e.sandwich("p",4)[i]}),a.mul({two,jq,e.sandwich("q",4)[i]}),
            a.mul({minus,e.sandwich(w,4)[i]})});
        // D/4 times the angular coefficient, divided by (1-eps).
        // Retain the first variation before multiplying the UV pole.
        const Id uv=derivative?zero:a.mul({at4,at4,a.exact(mpq_class(1,4))});
        const Id rational=derivative?zero:a.add({uv,a.mul({minus,at4,deriv})});
        const Id field=derivative?zero:minus,yukawa=scalar?minus:zero;
        const Id shift=a.mul({a.add({field,yukawa}),a.add({a.integer(4),a.mul({a.integer(3),lm})})});
        return {
            expr(a.add({uv,field,a.mul({a.integer(3),yukawa})})),expr(zero),
            expr(a.add({a.mul({half,n0,j}),a.mul({two,field})})),
            expr(a.add({a.mul({half,n0,jl}),a.mul({minus,n1[i]}),
                        a.mul({minus,half,quadratic}),a.mul({uv,l}),rational,shift}))
        };
    }
    open_series light() const {
        // The independent massless angular projection supplies the
        // polynomial at zero logarithm before analytic continuation.
        const auto p=current_projection();
        const Id x=a.atom("LoopLightLog");
        auto integer=[&](R n) {
            require(std::round(n)==n,"Expected integral coefficients of the cut");
            return a.integer(int(n));
        };
        const Id d=integer(p.double_pole),s=integer(p.single_pole);
        return {expr(zero),expr(d),expr(a.add({s,a.mul({x,d})})),
                expr(a.add({integer(p.finite),a.mul({x,s}),a.mul({x,x,d,a.exact(mpq_class(1,2))})}))};
    }
};

template<class F> C integrate(const F& f,R l,R r,C fl,C fc,C fr,C whole,R tol,int depth) {
    const R h=(r-l)/2,mid=l+h;
    const C a=f(l+h/2),b=f(mid+h/2);
    const C x=h*(fl+4.L*a+fc)/6.L,y=h*(fc+4.L*b+fr)/6.L;
    const C delta=x+y-whole;
    if (std::abs(delta)<=15*tol) return x+y+delta/15.L;
    if (!depth) throw std::runtime_error("Open-line moment failed to converge");
    return integrate(f,l,mid,fl,a,fc,x,tol/2,depth-1)+integrate(f,mid,r,fc,b,fr,y,tol/2,depth-1);
}
template<class F> C integral(const F& f) {
    const C a=f(0.L),b=f(.5L),c=f(1.L),whole=(a+4.L*b+c)/6.L;
    return integrate(f,0,1,a,b,c,whole,2.e-14L*(1+std::abs(whole)),28);
}

// J0 = integral 1/b, JLog = integral log(mu^2/b)/b. Rotate to
// 2u-1 = beta tanh(v/2) before integrating above the pair threshold.
// Positive imaginary part of J0 fixes the side of the timelike cut.
void moments(std::map<std::string,C>& p,R s,R m,R mu) {
    if (!m) {
        require(s!=0,"Scaleless light current");
        p["LoopLightLog"]=C(std::log(mu*mu/std::abs(s)),s>0?pi:0);
        return;
    }
    const R mm=m*m,lm=std::log(mu*mu/mm);
    p["LoopMassLog"]=lm;
    if (s==0) {
        p["LoopJ0"]=1/mm; p["LoopJLog"]=lm/mm; p["LoopLog"]=lm;
        return;
    }
    require(s!=4*mm,"Singular pair threshold");
    if (std::abs(s)<mm) {
        auto b=[&](R u){return mm-s*u*(1-u);};
        p["LoopJ0"]=integral([&](R u){return 1/b(u);});
        p["LoopJLog"]=integral([&](R u){return std::log(mu*mu/b(u))/b(u);});
        p["LoopLog"]=integral([&](R u){return std::log(mu*mu/b(u));});
        return;
    }
    const bool below=s>0 && s<4*mm;
    const C beta=std::sqrt(C((s-4*mm)/s,0));
    const C w=below?C(0,-2*std::atan(1/beta.imag())):
        C(2*std::log1p(beta.real())+std::log(std::abs(s)/(4*mm)),s>0?-pi:0);
    const C logb(std::log(mu*mu/std::abs(mm-s/4)),s>4*mm?pi:0);
    const C j=below?C(-2*w.imag()/(s*beta.imag()),0):-2.L*w/(s*beta);
    p["LoopJ0"]=j;
    if (s>0 && std::abs(beta)<.25L) {
        // At threshold cosh(t w/2) develops a zero at t=1. Split it
        // as (pi-i t w)/2 times sinh(u)/u, u=(t w+i pi)/2. Integrate
        // the logarithm of the first factor exactly on the same cut.
        const C end=below?C(2*std::atan(beta.imag())/pi,0):C(0,-w.real()/pi);
        const C leading=std::log(pi/2)-1-end*std::log(end)/(1.L-end);
        const auto smooth=integral([&](R t) {
            const C u=(t*w+C(0,pi))/2.L;
            return std::log(std::sinh(u)/u);
        });
        p["LoopJLog"]=j*(logb+2.L*(leading+smooth));
    } else {
        p["LoopJLog"]=j*integral([&](R t){return logb+2.L*std::log(std::cosh(t*w/2.L));});
    }
    p["LoopLog"]=lm+2-beta*w;
}


// b=(1-u)M^2+u m^2-s u(1-u). Split the integral at the minimum
// above threshold. Each half has its own rapidity, with the same -i0.
void transition_moments(std::map<std::string,C>& p,R s,R m,R M,R mu,bool quadratic=false) {
    const R m2=m*m,M2=M*M,threshold=(m+M)*(m+M);
    require(s!=threshold,"Singular pair threshold");
    p["LoopMassLog"]=std::log(mu*mu/(m*M));
    if (s<threshold) {
        // A light charged end can have support on a fraction m²/M²
        // of the interval. Resolve each endpoint in its own distance,
        // including the Jacobian, and form b as two positive terms.
        auto moment=[&](int n) {
            C total{};
            const R scale=quadratic && n!=2?m2+M2+std::abs(s):1;
            for (bool right:{false,true}) {
                const R a=right?m:M,b=right?M:m;
                const R r=a*a/(m2+M2+std::abs(s)),l=std::log1p(.5L/r);
                total+=integral([&](R t) {
                    const R z=r*std::expm1(l*t),jac=scale*l*(z+r);
                    const R y=(1-z)*a-z*b,den=y*y+z*(1-z)*(threshold-s);
                    if (n==0) return jac/den;
                    if (n==1) return (right?1-z:z)*jac/den;
                    if (n==4) return (right?1-z:z)*(right?1-z:z)*jac/den;
                    const R log=std::log(mu*mu/den);
                    return n==2?jac*log:jac*log/den;
                });
            }
            return total/scale;
        };
        if (quadratic) p["LoopJ2"]=moment(4);
        p["LoopJ0"]=moment(0);
        p["LoopJ1"]=moment(1);
        p["LoopLog"]=moment(2);
        p["LoopJLog"]=moment(3);
        return;
    }
    const R beta=std::sqrt((1-threshold/s)*(1-(M-m)*(M-m)/s));
    const C logb(std::log(4*mu*mu/(s*beta*beta)),pi);
    C j{},jl{};
    for (R z:{m2,M2}) {
        const C w(2*std::log(1+beta+(2*z-m2-M2)/s)+std::log(s/(4*z)),-pi);
        const C half=-w/(s*beta);
        j+=half;
        jl+=half*integral([&](R u){return logb+2.L*std::log(std::cosh(u*w/2.L));});
    }
    const R slope=m2-M2-s;
    const C j1=(std::log(m2/M2)-slope*j)/(2*s);
    p["LoopJ0"]=j;
    p["LoopJ1"]=j1;
    if (quadratic) p["LoopJ2"]=(1.L-slope*j1-M2*j)/s;
    p["LoopLog"]=std::log(mu*mu/m2)+2-slope*j1-2*M2*j;
    p["LoopJLog"]=jl;
}

struct evaluate {
    std::map<std::string,C> p;
    C value(const Algebra& a,Id id) const {
        const auto& n=a.node(id);
        mpq_class q;
        if (a.number(id,q)) return std::stold(q.get_num().get_str())/std::stold(q.get_den().get_str());
        if (n.head=="Times" || n.head=="Plus") {
            const bool product=n.head=="Times";
            C result=product?1.L:0.L;
            for (Id v:n.args) {
                const C x=value(a,v);
                result=product?result*x:result+x;
            }
            return result;
        }
        if (n.head=="Power" && a.number(n.args.at(1),q) && q.get_den()==1)
            return std::pow(value(a,n.args.at(0)),int(q.get_num().get_si()));
        const auto name=a.format(id);
        const auto it=p.find(name);
        if (it==p.end()) throw std::invalid_argument("Missing open-line input "+name);
        return it->second;
    }
    C operator()(const amp_expression& f) const {
        Algebra a;
        const auto id=validation_detail::import_expression(a,f);
        const auto z=value(a,id);
        require(std::isfinite(z.real()) && std::isfinite(z.imag()),"Nonfinite open-line value");
        return z;
    }
    open_value operator()(const open_series& f) const {
        return {(*this)(f.uv),(*this)(f.double_pole),(*this)(f.single_pole),(*this)(f.finite)};
    }
};
} // namespace

// The two chiral scalar ends enter with the same sign for the scalar
// and with opposite signs for the pseudoscalar. Passing p through the
// latter changes the sign of its mass term, just as for the axial end.
pair_vertex_formula sew_pair_vertex() {
    Algebra a;
    const auto m=a.atom("LoopM"),s=a.atom("LoopS");
    const auto c=a.add({a.pow(m,2),a.mul({a.exact(mpq_class(-1,2)),s})});
    builder b{a,{"LoopM","LoopM","0"},m,m,c,a.integer(0)};
    return {b.massive(false,1),b.massive(false,-1),b.massive(false,1,true),
            b.massive(true,1),b.massive(true,-1)};
}

// A photon at the common corner with its two adjacent massive
// lines on shell gives Delta = r²[(1-t)u + tv - t(1-t)w].
// The radial integral produces -1/(2 epsilon). Keep the log
// of the angular polynomial for the finite part.
std::array<C,2> soft_current_triangle(R u,R v,R w,R mu) {
    require(u>0 && v>0,"Expected two massive lines at a soft corner");
    std::map<std::string,C> terms;
    if (u==v) moments(terms,w,std::sqrt(u),mu);
    else transition_moments(terms,w,std::sqrt(v),std::sqrt(u),mu);
    const auto j=terms.at("LoopJ0");
    return {j/2.L,terms.at("LoopJLog")/2.L};
}

// A soft corner has barycentric weights (1-r,r(1-z),rz) in
// the order i,j,k. Each power of r removes the soft endpoint pole.
// Integrate it analytically before evaluating the angular moments.
std::array<triangle_moments,2> soft_triangle_moments(
        R p2,R s,R q2,R u,R v,R w,R mu) {
    int i,j,k;
    R gap;
    if (!u && p2==v && q2==w) { i=0; j=1; k=2; gap=s; }
    else if (!v && p2==u && s==w) { i=1; j=0; k=2; gap=q2; }
    else if (!w && q2==u && s==v) { i=2; j=0; k=1; gap=p2; }
    else throw std::invalid_argument("Expected a soft triangle");
    const R mass[]={u,v,w};
    require(mass[j]>0 && mass[k]>0,"Collinear pole in massive soft triangle");
    std::map<std::string,C> f;
    transition_moments(f,gap,std::sqrt(mass[k]),std::sqrt(mass[j]),mu,true);
    const C a=f.at("LoopJ0"),b=f.at("LoopJ1"),c=f.at("LoopJ2");
    const C scalar=f.at("LoopJLog")/2.L;
    C first[3]{},second[3][3]{};
    first[i]=scalar+a;
    first[j]=b-a;
    first[k]=-b;
    second[i][i]=scalar+1.5L*a;
    second[i][j]=second[j][i]=(b-a)/2.L;
    second[i][k]=second[k][i]=-b/2.L;
    second[j][k]=second[k][j]=(c-b)/2.L;
    second[j][j]=b-(a+c)/2.L;
    second[k][k]=-c/2.L;
    triangle_moments ir{a/2.L};
    if (i) ir[i]=ir[2*i+1]=ir[0];
    return {ir,triangle_moments{scalar,first[1],first[2],second[1][1],second[1][2],second[2][2]}};
}

static open_line sew_line(const model& sm,const std::string& field,const std::string& other,
                          const std::string& current,fermion_sector sector,bool massless) {
    require(sector==fermion_sector::qcd || sector==fermion_sector::qed,"Choose QCD or photon exchange");
    const bool strong=sector==fermion_sector::qcd;
    const auto& f=sm.particle(field);
    const auto& right=sm.particle(other);
    require(right.name==other && right.spin2==1 && right.color==f.color,
            "Require fermions in the same color representation");
    const auto& boson=sm.particle(current);
    require(f.name==field && f.spin2==1 && boson.color==1 && (!strong || f.color==3),
            "Expected a singlet insertion on a charged fermion line");
    const bool scalar=boson.spin2==0;
    require(!scalar || !massless,"A massless Yukawa insertion vanishes");
    loop_sewing::planner plan(sm);
    loop_sewing::options opt;
    opt.proper_only=true;
    std::string exchange;
    plan.for_each_cycle({field,right.antiname,current},[&](const loop_sewing::cycle& loop) {
        if (loop.corners.size()!=3 || loop.closed_fermion) return true;
        const auto& link=sm.particle(loop.corners[0].next);
        if (link.spin2!=2 || link.mass!="0" || link.color!=(strong?8:1)) return true;
        require(exchange.empty() && loop.corners[1].leaves==2 && loop.corners[2].leaves==4 &&
                loop.corners[1].next==right.antiname && loop.corners[2].next==f.antiname &&
                loop.symmetry_divisor==1,"Unsupported open-line continuation");
        exchange=link.name;
        return true;
    },opt);
    require(!exchange.empty(),"No sewn massless vector exchange on this line");
    Algebra a(&sm.algebra());
    symbolic::inputs d(sm,a);
    const auto [g,h]=d.coupling(f,f,exchange);
    const auto other_end=d.coupling(right,right,exchange);
    require(g==h && other_end.first==g && other_end.second==g,"Non-universal vector exchange");
    const auto [gl,gr]=d.coupling(f,right,current);
    const auto half=a.exact(mpq_class(1,2)),zero=a.integer(0);
    const auto m=massless?zero:d.mass(field),M=massless?zero:d.mass(other);
    require(!scalar || other==field,"Require a diagonal Yukawa coupling");
    const auto c=a.mul({half,a.add({a.pow(m,2),a.pow(M,2),a.mul({a.integer(-1),a.atom("LoopS")})})});
    const auto norm=a.mul({a.pow(g,2),a.exact(strong?mpq_class(1,12):mpq_class(1,16)),a.pow(a.atom("Pi"),-2)});
    builder b{a,{massless?"0":f.mass,massless?"0":right.mass,boson.mass},m,M,c,zero};
    const auto v=a.mul({half,a.add({gl,gr})}),ax=a.mul({half,a.add({gl,a.mul({a.integer(-1),gr})})});
    return {scalar,massless,unsigned(f.color),b.expr(m),b.expr(M),b.expr(v),b.expr(ax),b.expr(norm),
            massless?b.light():b.massive(scalar,1),
            scalar?b.empty():(massless?b.light():b.massive(false,-1)),
            scalar||massless?b.empty():b.massive(false,1,true),
            scalar||massless||m==M?b.empty():b.massive(false,-1,true)};
}
open_line sew_open_line(const model& sm,const std::string& f,const std::string& current,
                        fermion_sector sector,bool massless) {
    return sew_line(sm,f,f,current,sector,massless);
}
open_line sew_open_line(const model& sm,const std::string& f,const std::string& other,
                        const std::string& current,bool massless) {
    return sew_line(sm,f,other,current,fermion_sector::qcd,massless);
}

evaluated_line evaluate_open_line(const open_line& line,const model& sm,R s,ew_inputs in,R alpha_s) {
    require(std::isfinite(s) && std::isfinite(in.scale) && in.scale>0,"Invalid scale or invariant");
    evaluate ev;
    for (const auto& [name,x]:symbolic::bindings(sm,in,alpha_s)) ev.p.emplace(name,x);
    ev.p["LoopS"]=s;
    ev.p["Pi"]=pi;
    const R m=ev(line.mass).real(),M=ev(line.other_mass).real();
    require((m>0 && M>0) || line.massless,"Use two positive masses or the two-massless projection");
    if (m!=M) transition_moments(ev.p,s,m,M,in.scale);
    else {
        moments(ev.p,s,m,in.scale);
        if (m) ev.p["LoopJ1"]=ev.p.at("LoopJ0")/2.L;
    }
    return {line.scalar,line.colors,s,m,M,ev(line.primary_coupling).real(),ev(line.axial_coupling).real(),
            ev(line.loop_factor).real(),ev(line.primary),ev(line.axial),ev(line.momentum),ev(line.axial_momentum)};
}

R soft_pair_weight(R beta,R x) {
    require(beta>=0 && beta<1 && std::abs(x)<=1,"Invalid massive dipole velocity or cosine");
    const R den=(1-beta*x)*(1+beta*x);
    return 4*beta*beta*(1-x)*(1+x)/(den*den);
}
namespace {
// Write z=tanh(y) and the two velocities as tanh(Y1), tanh(Y2).
// The narrow peaks at z=+1,-1 become smooth intervals. The tails
// fall at least as exp(-4 delta_y) beyond either emitter rapidity.
soft_integral soft_in_frame(R Y1,R Y2,R cutoff,R mu) {
    require(cutoff>0 && mu>0 && std::isfinite(cutoff) && std::isfinite(mu),"Invalid soft scale");
    const R length=Y1+Y2+48;
    const int n=int(std::ceil(length/4));
    const R h=length/n;
    const auto rule=loop_sewing::integral::unit_rule(40);
    R norm=0,extra=0;
    for (int i=0;i<n;++i) for (const auto& [t,w]:rule) {
        const R y=-Y2-24+h*(i+t);
        const R value=std::sinh(Y1+Y2)/(std::cosh(Y1-y)*std::cosh(Y2+y));
        const R weight=w*h*value*value;
        norm+=weight;
        extra-=weight*std::log(std::cosh(y));
    }
    return {-norm/2,norm*std::log(cutoff/mu)+extra};
}
}
soft_integral integrated_soft_rapidity(R y1,R y2,R cutoff,R mu) {
    require(y1>=0 && y2>=0 && std::isfinite(y1+y2) && y1+y2<512,"Invalid rapidities");
    return soft_in_frame(y1,y2,cutoff,mu);
}
soft_integral integrated_soft_pair(R beta,R cutoff,R mu) {
    require(beta>=0 && beta<1,"Invalid pair speed");
    return soft_in_frame(std::atanh(beta),std::atanh(beta),cutoff,mu);
}

namespace {
struct projection {
    R born=0,primary=0,axial=0,momentum=0;
    void include(R v,R a,R electric,R interference,R s,R m) {
        born+=v+a+electric+interference;
        primary+=v+electric+interference/2;
        axial+=a+interference/2;
        // The electric projection replaces V by V+(m-s/(4m))*momentum.
        if (m) momentum+=electric*(m-s/(4*m));
    }
    line_interference result(const evaluated_line& line,R weight) const {
        require(born>0 && weight>0,"Vanishing Born projection");
        auto sum=[&](C open_value::*part) {
            return (primary*(line.primary.*part)+axial*(line.axial.*part)+
                    momentum*(line.momentum.*part))/born;
        };
        return {born*weight,{sum(&open_value::uv),sum(&open_value::double_pole),
                             sum(&open_value::single_pole),sum(&open_value::finite)}};
    }
};
}

// The same signed p,p' contraction works for both decays. Crossing
// the incoming fermion reverses its completeness sum. Average only
// the parent spin, and sum colors only for a singlet parent.
line_interference transition_projection(const evaluated_line& line,bool incoming) {
    require(!line.scalar,"Require a transverse insertion");
    const R s=line.s;
    const R m=line.mass,M=line.other_mass;
    require(s>0 && std::isfinite(s) &&
            (incoming?M>m+std::sqrt(s):std::sqrt(s)>m+M),"Unphysical charged decay");
    const R c=(M*M+m*m-s)/2,d2=(c*c-M*M*m*m)/s;
    open_value sum{};
    R born=0;
    for (int eta:{1,-1}) {
        const R g=eta>0?line.primary_coupling:line.axial_coupling;
        const auto& j=eta>0?line.primary:line.axial;
        const auto& a=eta>0?line.momentum:line.axial_momentum;
        const R b=g*g*(2*d2+3*(c-eta*m*M));
        const R extra=g*g*(m+eta*M)*d2;
        born+=b;
        for (auto k:{&open_value::uv,&open_value::single_pole,&open_value::double_pole,&open_value::finite})
            sum.*k+=b*(j.*k)+extra*(a.*k);
    }
    require(incoming?born>0:born<0,"Invalid crossed Born projection");
    for (auto k:{&open_value::uv,&open_value::single_pole,&open_value::double_pole,&open_value::finite})
        sum.*k/=born;
    return {4*born*(incoming?.5L:-R(line.colors)/3),sum};
}
line_interference decay_projection(const evaluated_line& line) {
    const R s=line.s;
    if (line.mass!=line.other_mass) return transition_projection(line,false);
    const R m=line.mass,v=line.primary_coupling,a=line.axial_coupling;
    require(s>4*m*m && std::isfinite(s),"Decay below pair threshold");
    const R r=m*m/s;
    projection p;
    if (line.scalar) {
        p.include(v*v*(1-4*r),0,0,0,s,m);
        return p.result(line,line.colors*2*s);
    }
    p.include(v*v,(1-4*r)*a*a,2*r*v*v,0,s,m);
    return p.result(line,line.colors*4*s/3);
}
line_interference annihilation_projection(const evaluated_line& line,R x,
                     const std::vector<current_exchange>& terms) {
    require(!line.scalar,"Require transverse currents");
    const R s=line.s;
    require(line.mass==line.other_mass,"Unequal annihilation masses");
    const R m=line.mass,r=m*m/s;
    require(s>4*m*m && std::isfinite(s) && std::abs(x)<=1,"Unphysical pair production");
    const R beta=std::sqrt(1-4*r);
    projection p;
    for (int sign:{1,-1}) {
        R v=0,a=0;
        for (const auto& t:terms) {
            const R w=(sign==1?t.left:t.right)*t.weight;
            v+=w*t.vector;
            a+=w*t.axial;
        }
        p.include((1+x*x)*v*v,(1+x*x)*beta*beta*a*a,4*r*(1-x*x)*v*v,4*sign*x*beta*v*a,s,m);
    }
    return p.result(line,R(line.colors)/2);
}


namespace {
// For both crossings use w=2 E_g/P in the parent rest frame. The
// recoiling pair has mass sqrt(t)=(m+n) cosh(r). Integrating in r
// resolves the boundary layer where 1-w is of order (m+n)^2/P^2.
pair_rate inclusive(const evaluated_line& f,bool incoming,R mu,R fraction,unsigned order) {
    const R m=f.mass,M=f.other_mass,s=f.s;
    require(m>0 && M>0 && fraction>0 && fraction<=1,"Need positive masses and a valid soft fraction");
    const auto decay=incoming?transition_projection(f,true):decay_projection(f);
    const R P=incoming?M:std::sqrt(s),n=incoming?std::sqrt(s):M;
    const R Y=std::acosh(P/(m+n)),scale=(m+n)*(m+n)/(P*P);
    const R wmax=1-scale,cutoff=P*wmax*fraction/2;
    const R speed0=std::sqrt(wmax*(1-(m-n)*(m-n)/(P*P)));
    const auto soft=soft_in_frame(std::asinh(speed0*P/(2*m)),
                                    incoming?0:std::asinh(speed0*P/(2*n)),cutoff,mu);
    const R A=-2*soft.single_pole;
    require(std::abs(decay.ratio.single_pole.real()+soft.single_pole)<2.e-10L*(1+A),
            "Uncancelled infrared pole in the decay");
    R real=-A*std::log(fraction);
    for (const auto& [u,weight]:loop_sewing::integral::unit_rule(order)) {
        const R r=Y*u,t=std::pow((m+n)*std::cosh(r),2);
        const R w=scale*std::sinh(Y-r)*std::sinh(Y+r);
        const R b=std::tanh(r)*std::sqrt(1-(m-n)*(m-n)/t);
        const R y1=std::asinh(b*std::sqrt(t)/(2*m));
        const R sum=y1+(incoming?0:std::asinh(b*std::sqrt(t)/(2*n)));
        const R angular=sum<1.e-5L?4*sum*sum/3:4*(sum/std::tanh(sum)-1);
        // Integral of (x+y)^2/(xy) over the emission angle. Crossing
        // makes y negative and fixes it to -P^2 w for fermion decay.
        const R moment=incoming?3-(m*m-n*n)/t-4*y1/b:4*sum/b;
        const R g=f.primary_coupling,a=f.axial_coupling;
        R hard;
        if (f.scalar) {
            const auto h=angular_pair_moment(s,m,moment);
            hard=g*g*h.scalar*f.colors/decay.born;
        } else {
            const auto h=angular_transition_remainder(s,m,M,moment);
            const R average=incoming?-.5L:R(f.colors)/3;
            hard=average*(g*g*h.vector+a*a*h.axial)/decay.born;
        }
        const R density=(b*t*angular/(P*P*speed0)-A)/w+P*P*w*b*hard/(4*speed0);
        real+=weight*2*Y*std::tanh(r)*(t/(P*P))*density;
    }
    const R width=speed0*decay.born/(16*pi*P);
    const R virt=decay.ratio.finite.real();
    require(std::isfinite(real),"Nonfinite inclusive rate");
    return {width,virt,soft.finite,real,width*(1+2*f.loop_factor*(virt+soft.finite+real))};
}
} // namespace

pair_rate inclusive_pair(const open_line& line,const model& sm,R s,ew_inputs in,
                         R alpha_s,R fraction) {
    const auto f=evaluate_open_line(line,sm,s,in,alpha_s);
    require(f.mass==f.other_mass,"Use inclusive_transition for unequal masses");
    return inclusive(f,false,in.scale,fraction,96);
}

pair_rate inclusive_transition(const open_line& line,const model& sm,R s,bool incoming,
                               ew_inputs in,R alpha_s,R fraction,unsigned order) {
    require(!line.scalar,"Need a transverse current");
    return inclusive(evaluate_open_line(line,sm,s,in,alpha_s),incoming,in.scale,fraction,order);
}
} // namespace hepcat::sm_loop
