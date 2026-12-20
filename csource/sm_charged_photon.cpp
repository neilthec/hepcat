#include "sm_charged_photon.hpp"
#include "sm_real_transition.hpp"
#include "sm_symbolic_inputs.hpp"
#include "loop_integral.hpp"
#include <cmath>
#include <map>
#include <stdexcept>

namespace hepcat::sm_loop {
namespace {
using R=long double;
const R pi=std::acos(-1.L);
R sq(R v) { return v*v; }
void check(bool ok,const char* msg) { if (!ok) throw std::invalid_argument(msg); }

// Embed the equal-charge spin sum with both actual pole masses.
Id bind(Algebra& a,Id k,const std::map<Id,Id>& entries) {
    if (auto i=entries.find(k);i!=entries.end()) return i->second;
    const auto& n=a.node(k);
    if (n.args.empty() || n.head=="ModelParameter") return k;
    auto v=n.args;
    for (auto& x:v) x=bind(a,x,entries);
    return v==n.args?k:a.call(n.head,v);
}

struct decay {
    const bool incoming;
    R s,m,M,P,n,q,r,v,a,average;
    // Emission invariants are x=2 p_f.k and y=2 p_gbar.k, with y<0
    // for a decaying g. Final masses are m,n and parent mass is P.
    decay(const charged_photon_formula& f,const model& sm,ew_inputs in)
        : incoming(f.incoming_fermion),s(sq(in.mw)) {
        Algebra arena;
        validation::parameters pars;
        for (const auto& [name,value]:symbolic::bindings(sm,in)) pars[name]=value;
        auto value=[&](Id k){return validation::evaluate_scalar(arena,k,pars).real();};
        auto read=[&](const amp_expression& e){return value(validation_detail::import_expression(arena,e));};
        const auto& p=sm.particle(f.field);
        m=value(arena.parse(p.mass));
        M=value(arena.parse(sm.particle(f.partner).mass));
        P=incoming?M:in.mw;
        n=incoming?in.mw:M;
        q=read(f.first_charge); r=read(f.second_charge);
        v=read(f.primary_coupling); a=read(f.axial_coupling);
        average=incoming?-.5L:R(p.color)/3;
        check(P>m+n,"Closed charged-current decay");
    }
    R sum(real_transition_weights w) const {
        return average*(sq(v)*w.vector+sq(a)*w.axial);
    }
    R born() const {return sum(real_transition_born(s,m,M));}
};

// The angular integral of the squared transverse soft emission at a
// given recoil mass. a,b are the two physical outgoing charges.
// When one particle is neutral its rapidity is irrelevant.
R soft_norm(R a,R b,R y,R Y) {
    auto norm=[](R u) {
        const R w=u*u;
        return u<1.e-3L?4*w*(1.L/3+w*(-1.L/45+2*w/945)):4*(u/std::tanh(u)-1);
    };
    return a*(a+b)*norm(y)+b*(a+b)*norm(Y)-a*b*norm(y+Y);
}

// The dimensionally continued angle contributes log(1-z^2)/2.
// The rapidity u=atanh(z) resolves the narrow peaks for light masses.
R soft_log(R a,R b,R y,R Y) {
    const R span=y+Y+48;
    const auto bins=unsigned(std::ceil(span/4));
    const auto h=span/bins;
    static const auto nodes=loop_sewing::integral::unit_rule(40);
    R result=0;
    for (unsigned j=0;j<bins;++j) for (auto [t,weight]:nodes) {
        const R u=-Y-24+h*(j+t);
        const R A=std::sinh(y)/std::cosh(y-u),B=std::sinh(Y)/std::cosh(Y+u);
        result-=weight*h*sq((a*A-b*B)/std::cosh(u))*std::log(std::cosh(u));
    }
    return result;
}
} // namespace

charged_photon_formula sew_charged_photon(const model& sm,const std::string& field,
                                           const std::string& partner,const std::string& boson,
                                           bool incoming) {
    const auto& f=sm.particle(field);
    const auto& g=sm.particle(partner);
    check((boson=="W+" || boson=="W-") && f.name==field && g.name==partner &&
          f.spin2==1 && g.spin2==1 && f.color==g.color,"Expected two fermion fields and a W");
    Algebra a(&sm.algebra());
    symbolic::inputs d(sm,a);
    const auto zero=a.integer(0),half=a.exact(mpq_class(1,2));
    auto charge=[&](const model_particle& p) {
        const std::vector<std::string> ends{p.name,p.antiname,"A.+"};
        for (const auto& row:sm.vertices()) if (row.legs==ends)
            return a.mul({d.coupling(p,p,"A.+").first,a.pow(d.e,-1)});
        return zero;
    };
    const auto q=charge(f),r=charge(g);
    const auto [gl,gr]=d.coupling(f,g,boson);
    const auto v=a.mul({half,a.add({gl,gr})});
    const auto ax=a.mul({half,a.add({gl,a.mul({a.integer(-1),gr})})});
    const auto x=a.atom("s13"),y=a.atom("s23");
    // Contracting the longitudinal part of the massive vector removes
    // the leftover (p_f+p_gbar) insertion in the three-vector product.
    // This leaves the difference of the two signed emission numerators
    // even for unequal masses. Their common factor is now manifest.
    const auto factor=a.mul({d.e,a.add({a.mul({q,y}),a.mul({r,x})}),a.pow(a.add({x,y}),-1)});
    const auto currents=symbolic_real_transition();
    auto attach=[&](const amp_expression& k) {
        return bind(a,validation_detail::import_expression(a,k),
                    {{a.atom("m"),d.mass(field)},{a.atom("M"),d.mass(partner)}});
    };
    mpq_class avg=incoming?mpq_class(-1,2):mpq_class(f.color,3);
    avg.canonicalize();
    const auto square=a.mul({a.exact(avg),a.pow(factor,2),
        a.add({a.mul({a.pow(v,2),attach(currents.vector)}),a.mul({a.pow(ax,2),attach(currents.axial)})})});
    const auto& w=sm.particle(boson);
    auto expr=[&](Id id){return amp_expression(a,id,{f.mass,g.mass,w.mass});};
    // The Born projector of the two opposite spinor ends. For the
    // axial projection interchange (m-M)^2 and (m+M)^2.
    const auto one=a.integer(1),s=a.atom("LoopS");
    auto square_of=[&](Id i){return a.pow(i,2);};
    auto diff=[&](Id i,Id j){return a.add({i,a.mul({a.integer(-1),j})});};
    auto root=[&](Id i){return a.call("Power",{i,half});};
    const auto m=d.mass(field),M=d.mass(partner);
    auto weight=[&](Id i,Id j) {
        return a.mul({a.integer(4),diff(s,i),a.add({one,a.mul({half,j,a.pow(s,-1)})})});
    };
    const auto l=square_of(diff(m,M)),h=square_of(a.add({m,M}));
    const auto born=a.mul({a.exact(avg),a.add({a.mul({square_of(v),weight(l,h)}),
                                               a.mul({square_of(ax),weight(h,l)})})});

    // Map the angle z of f to the two signed radiation invariants.
    // P is the decaying mass, n is the other outgoing particle mass.
    const auto ps=incoming?square_of(M):s,n=incoming?d.mass(boson):M;
    const auto energy=a.atom("x"),angle=a.atom("z");
    const auto pair=a.mul({ps,diff(one,energy)});
    const auto threshold=square_of(a.add({m,n})),lower=square_of(diff(m,n));
    const auto end=diff(one,a.mul({threshold,a.pow(ps,-1)}));
    auto speed=[&](Id t) {
        return a.mul({root(a.mul({diff(t,threshold),diff(t,lower)})),a.pow(t,-1)});
    };
    const auto v0=speed(ps),velocity=speed(pair);
    auto share=[&](Id t,Id speed) {
        return a.mul({half,diff(a.add({one,a.mul({diff(square_of(m),square_of(n)),a.pow(t,-1)})}),
                                a.mul({speed,angle}))});
    };
    const auto A0=share(ps,v0),A=share(pair,velocity);
    const auto total=a.mul({ps,energy});
    const auto event=bind(a,square,{{x,a.mul({total,A})},
                                    {y,a.mul({total,incoming?a.integer(-1):diff(one,A)})}});
    const auto b=incoming?diff(r,q):diff(zero,r);
    const auto cos2=diff(one,square_of(angle));
    const auto W=a.mul({square_of(a.mul({half,v0})),cos2,
                  square_of(diff(a.mul({q,a.pow(A0,-1)}),a.mul({b,a.pow(diff(one,A0),-1)})))});
    const auto pi_inv=a.pow(a.atom("Pi"),-2);
    const auto soft=a.mul({a.exact(mpq_class(1,8)),born,square_of(d.e),pi_inv,W});
    const auto log_arg=a.mul({ps,square_of(end),cos2,a.exact(mpq_class(1,4)),a.pow(a.atom("mu2"),-1)});
    const auto density=a.mul({total,velocity,event,a.pow(v0,-1),pi_inv,a.exact(mpq_class(1,32))});
    return {field,partner,boson,incoming,amp_expression(a,square,{f.mass,g.mass,"0",w.mass}),
            expr(q),expr(r),expr(v),expr(ax),expr(born),
            {expr(a.mul({a.exact(mpq_class(-1,2)),soft})),
             expr(a.mul({half,soft,a.call("Log",{log_arg})})),
             expr(diff(density,a.mul({soft,a.pow(energy,-1)})))}};
}

R radiative_square(const charged_photon_formula& f,const model& sm,ew_inputs in,R x,R y) {
    const decay d(f,sm,in);
    const R sum=d.incoming?-y:x+y;
    const R A=x/sum,B=d.incoming?1-A:y/sum;
    const R t=sq(d.P)-sum;
    check(x>0 && (d.incoming?y<0:y>0) && A>0 && B>0 && t>0 &&
          t*A*B>=sq(d.m)*B+sq(d.n)*A-1.e-11L*t*A*B,"Unphysical radiation invariants");
    const R effective=(d.q*y+d.r*x)/(x+y);
    return 4*pi*in.alpha*sq(effective)*d.sum(real_transition(d.s,d.m,d.M,x,y));
}

integrated_photon integrate_photon(const charged_photon_formula& f,const model& sm,ew_inputs in,R fraction) {
    const decay d(f,sm,in);
    check(fraction>0 && fraction<=1,"Invalid subtraction fraction");
    const R m=d.m,n=d.n,P=d.P,Q=d.q,Rp=d.r;
    const R a=Q,b=d.incoming?Rp-Q:-Rp;
    check((m>0 || a==0) && (n>0 || b==0),"Charged daughter requires a nonzero mass");
    const R born=d.born(),p2=sq(P),threshold=sq(m+n);
    const R end=1-threshold/p2,speed=std::sqrt(end*(1-sq((m-n)/P)));
    const R limit=std::acosh(P/(m+n));
    auto rapidity=[](R p,R mass){return mass?std::asinh(p/mass):0.L;};
    const R y0=rapidity(P*speed/2,m),Y0=rapidity(P*speed/2,n);
    const R pole_norm=soft_norm(a,b,y0,Y0);
    const R soft=pole_norm*std::log(P*end*fraction/(2*in.scale))+soft_log(a,b,y0,Y0);
    R real=-born*pole_norm*std::log(fraction);

    // Integrate the photon energy w=2E/P via the recoil mass squared
    // t=P^2(1-w). The angular integration reduces to the moments of
    // F^2 and F^2 (x+y)^2/(xy), where F=(Q y + Rp x)/(x+y).
    static const auto nodes=loop_sewing::integral::unit_rule(128);
    for (auto [u,weight]:nodes) {
        const R h=u*limit,t=threshold*sq(std::cosh(h));
        const R w=threshold/p2*std::sinh(limit-h)*std::sinh(limit+h);
        const R v=std::tanh(h)*std::sqrt(sq(std::tanh(h))+4*m*n/t);
        const R p=v*std::sqrt(t)/2;
        const R y=rapidity(p,m),Y=rapidity(p,n);
        const R A=(1+(m*m-n*n)/t)/2;
        R f2,ft;
        if (d.incoming) {
            f2=2*sq(Rp)-8*Rp*b*Y/v+2*sq(b)*t/d.s;
            ft=4*Q*Rp-2*sq(Rp)*A-4*sq(Q)*y/v;
        } else {
            f2=2*(sq(Q*(1-A)+Rp*A)+sq((Q-Rp)*v)/12);
            ft=4*(sq(Q)*y+sq(Rp)*Y)/v-2*sq(Q-Rp);
        }
        const R hard=f2/2*d.sum(angular_transition_remainder(d.s,d.m,d.M,2*ft/f2));
        const R density=(v*t/(p2*speed)*soft_norm(a,b,y,Y)-pole_norm)*born/w
                         +p2*w*v*hard/(4*speed);
        real+=weight*2*limit*std::tanh(h)*(t/p2)*density;
    }
    const R norm=in.alpha/(2*pi);
    return {0,-norm*born*pole_norm/2,norm*(born*soft+real)};
}

} // namespace hepcat::sm_loop
