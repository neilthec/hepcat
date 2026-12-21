#include "qed_loop_symbolic.hpp"
#include "validation_numeric.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <stdexcept>

namespace hepcat::qed_loop {
namespace {
using R=real;
using C=value;
const R pi=std::acos(-1.L);

void require(bool ok,const char* message) {
    if (!ok) throw std::invalid_argument(message);
}

// Removing sqrt(2) from each helicity leaves the squared weight of
// either pairing. The two rows must describe the same charged particle.
Id coupling(Algebra& a,const model& m) {
    require(!m.is_feynman(),"Use the constructive QED model");
    Id factors[2]{};
    for (int h:{0,1}) {
        const std::vector<std::string> legs{"e","E",h?"A.-":"A.+"};
        const model_vertex* row=nullptr;
        for (const auto& v:m.vertices()) if (v.legs==legs) {
            require(!row && !v.pending_constructive_derivation,"Unresolved or duplicate QED emission");
            row=&v;
        }
        require(row,"Missing QED emission");
        const auto& n=a.node(row->expression);
        require(n.head=="Times" && n.args.size()==2,"Expected a minimal chiral product");
        bool bracket=false,link=false;
        for (auto k:n.args) {
            const auto& b=a.node(k);
            require(b.args.size()==2,"Expected two charged ends");
            if (b.head=="SpinorChain") {
                for (int i:{0,1}) {
                    const auto& x=a.node(b.args[i]);
                    require(x.head=="Spinor" && x.args.size()==3 &&
                        a.node(x.args[0]).head=="\"Spin\"" &&
                        a.node(x.args[1]).head==(h?"\"Square\"":"\"Angle\"") &&
                        a.leg(x.args[2])==i+1,"Unexpected QED spinor structure");
                }
                bracket=true;
            } else {
                link=b.head.substr(b.head.find_last_of(char(96))+1)==(h?"xTildeFactor":"xFactor")
                     && a.leg(b.args[0])==1 && a.leg(b.args[1])==2;
            }
        }
        require(bracket && link,"Expected a QED helicity factor and bracket");
        factors[h]=row->factor;
    }
    require(factors[0]==factors[1],"Unequal chiral couplings in the QED input");
    return normalize_parameter_powers(a,a.mul({a.exact(mpq_class(1,2)),factors[0],factors[1]}));
}

// Integral of x^n log|x-r|. Expand the logarithm for a remote root
// to avoid subtracting two large powers of r when the invariant is small.
R log_root(C r,unsigned n) {
    if (std::abs(r)>1.5L) {
        C power=1.L/r,sum{};
        for (unsigned k=1;k<=128;++k) {
            const C term=power/R(k*(n+k+1));
            sum+=term;
            if (std::abs(term)<std::numeric_limits<R>::epsilon()*std::abs(sum)) break;
            power/=r;
        }
        return std::log(std::abs(r))/(n+1)-sum.real();
    }
    C p{1},sum{};
    for (unsigned j=0;j<=n;++j) {
        sum-=p/R(n+1-j);
        p*=r;
    }
    if (r!=C(1)) sum+=(1.L-p)*std::log(1.L-r);
    if (r!=C{}) sum+=p*std::log(-r);
    return sum.real()/(n+1);
}

// The residue uses d/ds at s=m^2 only. For positive photon mass use
// t=1-x so that the small mass is resolved even very near the endpoint.
// This integral is real. For a massless photon integrate t^(-1-2 eps)
// before expanding, keeping the endpoint pole distinct from the UV pole.
symbolic_term slope(unsigned n,R u,R v,R mu2) {
    if (v==0) {
        R harmonic=0;
        for (unsigned k=1;k<=n+1;++k) harmonic+=1.L/k;
        return {0,-.5L/u,(-harmonic-.5L*std::log(mu2/u))/u};
    }
    // Write t/(1-t) = exp(y), then t=1/(1+exp(-y)).
    // Resolve a small regulator by extending the range in y.
    R previous=0;
    const R reach=48+std::abs(std::log(v)-std::log(u));
    for (unsigned steps=4;steps<=128;steps*=2) {
        R sum=0;
        const int end=int(std::ceil(steps*reach));
        for (int i=-end;i<=end;++i) {
            const R y=R(i)/steps,w=std::exp(-std::abs(y));
            const R t=(y<0?w:1)/(1+w),x=(y<0?1:w)/(1+w);
            sum+=t*t*std::pow(x,int(n+2))/(u*t*t+v*x);
        }
        sum/=steps;
        if (steps>4 && std::abs(sum-previous)<1.e-13L*std::abs(sum)) return {0,0,sum};
        previous=sum;
    }
    throw std::runtime_error("QED residue integral did not converge");
}

symbolic_term bubble(unsigned n,bool prime,R s,R u,R v,R mu2) {
    require(u>0 && v>=0 && std::isfinite(s) && std::isfinite(u+v),"Invalid QED bubble arguments");
    if (prime) {
        require(s==u,"The QED residue derivative requires the external electron pole");
        return slope(n,u,v,mu2);
    }
    const R weight=1.L/(n+1);
    const R h=v-u-s;
    if (!s) {
        const R f=h==0?weight*std::log(mu2/u):weight*std::log(mu2/std::abs(h))-log_root(-u/h,n);
        return {weight,0,f};
    }
    const R plus=std::sqrt(u)+std::sqrt(v),minus=std::sqrt(u)-std::sqrt(v);
    const R threshold=plus*plus;
    const C d=std::sqrt(C((s-threshold)*(s-minus*minus)));
    const C q=-.5L*(h+(h<0?-d:d));
    const C r0=v==0?C(1):q/s,r1=v==0?C(u/s):u/q;
    const R finite=weight*std::log(mu2/std::abs(s))-log_root(r0,n)-log_root(r1,n);
    R imag=0;
    if (s>threshold) {
        const auto power=[&](C r){return std::pow(r.real(),int(n+1));};
        imag=pi*weight*std::abs(power(r1)-power(r0));
    }
    return {weight,0,C(finite,imag)};
}

// Integral of -x^n log(1-z x(1-x)). For |z| <= 1/2 the expansion
// parameter is at most 1/8. Integrate each power exactly with the beta
// integral and keep B_n(0) separate until the charge subtraction.
R shifted_bubble(unsigned n,R z) {
    R step=z/((n+2)*(n+3)),result=step;
    for (unsigned k=1;k<=64;++k) {
        step*=z*k*(n+k+1)/((n+2*k+2)*(n+2*k+3));
        const R next=result+step;
        if (next==result) break;
        result=next;
    }
    return result;
}

// Retain the epsilon coefficient of a tree factor until it has multiplied
// every UV and IR pole. No products of two integrated loops are admitted.
struct term {
    C uv{},ir{},finite{},eps{};
    bool loop=false;
    C origin{}; // momentum-independent part of an equal-mass bubble
};
struct evaluator {
    const Algebra& a;
    validation::parameters pars;
    R mu2;
    std::map<Id,term> cache;

    term get(Id i) {
        auto it=cache.find(i);
        if (it!=cache.end()) return it->second;
        return cache.emplace(i,visit(i)).first->second;
    }
    R scalar(Id i) {
        auto val=get(i);
        require(!val.loop && val.eps==C{} && val.finite.imag()==0,"Expected a real scalar parameter");
        return val.finite.real();
    }
    term visit(Id i) {
        const auto& n=a.node(i);
        const auto& v=n.args;
        const auto& h=n.head;
        if (h=="D" && !n.compound) return {0,0,4,-2};
        if (h=="Plus") {
            term z{};
            for (auto k:v) {
                const auto x=get(k);
                z={z.uv+x.uv,z.ir+x.ir,z.finite+x.finite,z.eps+x.eps,z.loop||x.loop,
                   z.origin+x.origin};
            }
            return z;
        }
        if (h=="Times") {
            term z{0,0,1};
            for (auto k:v) {
                const auto x=get(k);
                require(!z.loop || !x.loop,"Two-loop product in QED coefficient");
                z={z.uv*x.finite+z.finite*x.uv,z.ir*x.finite+z.finite*x.ir,
                   z.finite*x.finite+z.eps*(x.uv+x.ir)+x.eps*(z.uv+z.ir),
                   z.finite*x.eps+z.eps*x.finite,z.loop||x.loop,
                   z.origin*x.finite+z.finite*x.origin};
            }
            return z;
        }
        if (v.size()==3 && (h=="LoopB0" || h=="LoopB1" || h=="LoopB2" ||
                            h=="LoopB0Prime" || h=="LoopB1Prime")) {
            const unsigned n=h[5]-'0';
            const R s=scalar(v[0]),u=scalar(v[1]),w=scalar(v[2]);
            if (h.size()==6 && u>0 && u==w && std::abs(s)<=u/2) {
                const auto origin=bubble(n,false,0,u,w,mu2);
                return {origin.uv,origin.ir,shifted_bubble(n,s/u),0,true,origin.finite};
            }
            const auto f=bubble(n,h.size()>6,s,u,w,mu2);
            return {f.uv,f.ir,f.finite,0,true};
        }
        return {0,0,validation::evaluate_scalar(a,i,pars)};
    }
};
} // namespace

two_point_formula sew_two_point(const model& cubic,spin_scheme scheme) {
    require(scheme==spin_scheme::dimensional_reduction || scheme==spin_scheme::conventional,
            "Unknown QED dimensional spin prescription");
    const auto& e=cubic.particle("e");
    require(e.spin2==1 && e.antiname=="E" && e.mass!="0" && e.color==1 &&
            cubic.particle("A.+").mass=="0","Expected a massive charge and a photon");
    Algebra a(&cubic.algebra());
    const Id m=a.parse(e.mass),u=a.pow(m,2),v=a.pow(a.atom("LoopLambda"),2);
    const Id heavy=a.pow(a.atom("LoopPV"),2);
    const Id s=a.atom("LoopS"),zero=a.integer(0),two=a.integer(2),four=a.integer(4);
    const Id norm=a.mul({coupling(a,cubic),a.exact(mpq_class(1,16)),a.pow(a.atom("Pi"),-2)});
    auto neg=[&](Id i){return a.mul({a.integer(-1),i});};
    auto sub=[&](Id i,Id j){return a.add({i,neg(j)});};
    auto make=[&](Id i,bool photon=false) {
        const auto mass=photon?std::string("0"):e.mass;
        return amp_expression(a,a.mul({norm,a.factorSum(i)}),{mass,mass});
    };
    struct projections {
        symbolic_coefficients off,renormalized;
        amp_expression mass_shift,delta2,delta3;
    };
    auto assemble=[&](bool pv) {
        // Closing equal ends gives twice the trace of the identity.
        // Unlike ends give minus twice the adjugate. Continuing the spin
        // count to D changes these coefficients to D and 2-D.
        const Id spin=pv || scheme==spin_scheme::dimensional_reduction?four:a.atom("D");
        const Id unlike=sub(two,spin);
        auto electron=[&](Id p,bool prime,int n) {
            const std::string head=std::string(n?"LoopB1":"LoopB0")+(prime?"Prime":"");
            const Id light=a.call(head,{p,u,v});
            const Id moment=pv?sub(light,a.call(head,{p,u,heavy})):light;
            return a.mul({n?unlike:spin,moment});
        };
        auto photon=[&](Id p) {
            // The null projection of each chiral trace gives tr(h^2)=4
            // for h=diag(2,0) or its adjugate. The closed-line sign
            // cancels the sign of the shifted x(1-x) product.
            auto pair=[&](Id mass2) {
                return sub(a.call("LoopB1",{p,mass2,mass2}),a.call("LoopB2",{p,mass2,mass2}));
            };
            Id x=pair(u);
            if (pv) x=a.add({x,a.mul({a.integer(-2),pair(heavy)}),pair(sub(a.mul({two,heavy}),u))});
            return a.mul({a.integer(8),x});
        };
        const Id A=electron(s,false,1),B=electron(s,false,0),P=photon(s);
        const Id ar=electron(u,false,1),br=electron(u,false,0),pr=photon(zero);
        const Id slope=a.mul({two,u,a.add({electron(u,true,1),electron(u,true,0)})});
        const Id z2=a.add({ar,slope});
        return projections{{make(A),make(B),make(P,true)},
                           {make(sub(A,z2)),make(a.add({sub(B,br),slope})),make(sub(P,pr),true)},
                           make(a.mul({m,a.add({ar,br})})),make(z2),make(neg(pr),true)};
    };
    const auto dr=assemble(false),pv=assemble(true);
    return {dr.off,dr.renormalized,dr.mass_shift,dr.delta2,dr.delta3,
            pv.off,pv.renormalized,pv.mass_shift,pv.delta2,pv.delta3,cubic};
}

symbolic_term evaluate_two_point(const amp_expression& expr,const model& cubic,parameters p,real s) {
    require(std::isfinite(p.mass) && p.mass>0 && std::isfinite(p.charge) &&
            std::isfinite(p.photon_mass) && p.photon_mass>=0 && std::isfinite(s) &&
            std::isfinite(p.scale) && p.scale>0,"Invalid QED masses, scale or invariant");
    Algebra a;
    const auto root=validation_detail::import_expression(a,expr);
    auto pars=validation::model_parameters(cubic,{{"Me",p.mass},{"EE",p.charge}});
    pars["LoopS"]=s;
    pars["LoopLambda"]=p.photon_mass;
    if (p.pv_mass>std::max(p.mass,p.photon_mass) && std::isfinite(p.pv_mass)) pars["LoopPV"]=p.pv_mass;
    const auto t=evaluator{a,std::move(pars),p.scale*p.scale,{}}.get(root);
    const C finite=t.finite+t.origin;
    for (C z:{t.uv,t.ir,finite}) require(std::isfinite(std::abs(z)),"Nonfinite QED coefficient");
    return {t.uv,t.ir,finite};
}

dimensional_result two_point_formula::evaluate(parameters p,real s) const {
    require(p.photon_mass>0,"Use evaluate_two_point to keep the separate massless IR pole");
    auto at=[&](const amp_expression& expr){return evaluate_two_point(expr,cubic,p,s);};
    const auto a=at(bare.A),b=at(bare.B),t=at(bare.Pi);
    const auto m=at(mass_shift),z=at(delta2),w=at(delta3);
    return {{a.uv,b.uv,t.uv},{a.finite,b.finite,t.finite},
            {at(on_shell.A).finite,at(on_shell.B).finite,at(on_shell.Pi).finite},
            m.uv.real(),m.finite.real(),z.uv.real(),z.finite.real(),w.uv.real(),w.finite.real()};
}

result two_point_formula::evaluate_regulated(parameters p,real s) const {
    require(p.pv_mass>std::max(p.mass,p.photon_mass) && std::isfinite(p.pv_mass),
            "Pauli-Villars mass must exceed the light masses");
    const auto d=evaluate(p,s);
    auto at=[&](const amp_expression& expr){return evaluate_two_point(expr,cubic,p,s).finite;};
    auto coefficients_at=[&](const symbolic_coefficients& c){return coefficients{at(c.A),at(c.B),at(c.Pi)};};
    return {d,coefficients_at(regulated),coefficients_at(pv_subtracted),d.on_shell,
            at(pv_mass_shift).real(),at(pv_delta2).real(),at(pv_delta3).real()};
}

form_factor_formula sew_form_factors(const model& cubic) {
    Algebra a(&cubic.algebra());
    const auto& mass=cubic.particle("e").mass;
    const Id m2=a.pow(a.parse(mass),2),s=a.atom("LoopS"),one=a.integer(1);
    auto neg=[&](Id k){ return a.mul({a.integer(-1),k}); };
    auto complement=[&](Id k){ return a.add({one,neg(k)}); };
    const Id x=a.call("LoopX",{one}),y=a.call("LoopX",{a.integer(2)});
    const Id z=a.call("LoopX",{a.integer(3)}),t=complement(z);
    const Id d0=a.add({a.mul({m2,a.pow(t,2)}),a.mul({z,a.pow(a.atom("LoopLambda"),2)})});
    const Id ds=a.add({d0,neg(a.mul({s,x,y}))});

    // Project -N/2 after the shift. In B a A the wrong order p a p'
    // gives (s-3m^2)V + 2m a.(p+p') S. The correct order gives m^2 V.
    // A repeated momentum gives -m^2 V + m a.(p+p') S after averaging
    // x and y. Add the two mass links and the like-end trace separately.
    // Use coefficients in the basis 1, z, z(1-z), xy.
    const int wrong[]={0,1,0,1};   // (1-x)(1-y)
    const int correct[]={0,0,0,1}; // xy
    const int same[]={0,0,-1,-2};  // -x(1-x)-y(1-y)
    const int masses[]={1,0,0,0},trace[]={0,-2,0,0};
    const Id basis[]={one,z,a.mul({z,t}),a.mul({x,y})};
    std::vector<Id> electric,magnetic;
    for (unsigned i=0;i<4;++i) {
        const int v=masses[i]-3*wrong[i]+correct[i]-same[i];
        const int scalar=trace[i]+2*wrong[i]+same[i];
        // m a.(p+p') S = 2m^2 (V - T). The odd part integrates to zero.
        const int e=v+2*scalar;
        if (i==2) {
            electric.push_back(a.mul({a.integer(e),z}));
            electric.push_back(a.mul({a.integer(-e),a.pow(z,2)}));
        } else electric.push_back(a.mul({a.integer(e),basis[i]}));
        magnetic.push_back(a.mul({a.integer(-2*scalar),basis[i]}));
    }
    const Id b0=a.mul({m2,a.add(electric)});
    const Id bs=a.add({b0,a.mul({s,complement(x),complement(y)})});
    auto over=[&](Id i,Id j){return a.mul({i,a.pow(j,-1)});};
    const Id log=a.call("Log",{over(d0,ds)});
    const Id norm=a.mul({coupling(a,cubic),a.exact(mpq_class(1,16)),a.pow(a.atom("Pi"),-2)});
    auto density=[&](Id i){
        return amp_expression(a,a.mul({norm,a.integer(2),i}),{mass,mass,"0"});
    };
    return {density(a.add({log,over(bs,ds),neg(over(b0,d0))})),
            density(over(a.mul({m2,a.add(magnetic)}),ds)),cubic};
}

namespace {
// Evaluate the actual projected expression graph, including any analytic
// edit to the densities. The sole extra scalar heads are the two weights.
struct triangle {
    Algebra a;
    validation::parameters pars;
    std::array<Id,2> roots;
    triangle(const form_factor_formula& f,parameters p,R s) {
        require(p.mass>0 && std::isfinite(p.mass) && std::isfinite(p.charge) &&
                p.photon_mass>=0 && std::isfinite(p.photon_mass) &&
                std::isfinite(s) && s<4*p.mass*p.mass,"Expected a real subthreshold vertex");
        pars=validation::model_parameters(f.cubic,{{"Me",p.mass},{"EE",p.charge}});
        pars["LoopS"]=s;
        pars["LoopLambda"]=p.photon_mass;
        const Id x=a.call("LoopX",{a.integer(1)}),y=a.call("LoopX",{a.integer(2)});
        const Id z=a.call("LoopX",{a.integer(3)});
        auto bind=[&](auto&& self,Id k)->Id {
            if (k==z) return a.atom("VertexZ");
            if (k==x || k==y) return a.atom(k==x?"VertexX":"VertexY");
            const auto& n=a.node(k);
            if (!n.compound) return k;
            auto args=n.args;
            for (auto& j:args) j=self(self,j);
            return a.raw(n.head,std::move(args),true);
        };
        roots={bind(bind,validation_detail::import_expression(a,f.F1_minus_one)),
               bind(bind,validation_detail::import_expression(a,f.F2))};
    }
    std::array<C,2> operator()(R x,R y) {
        require(x>=0 && y>=0 && x+y<=1,"Outside the QED vertex triangle");
        pars["VertexX"]=x;
        pars["VertexY"]=y;
        pars["VertexZ"]=1-(x+y);
        return {validation::evaluate_scalar(a,roots[0],pars),validation::evaluate_scalar(a,roots[1],pars)};
    }
};
} // namespace

std::array<value,2> form_factor_formula::sample(parameters p,real s,real x,real y) const {
    return triangle(*this,p,s)(x,y);
}

std::array<value,2> form_factor_formula::integrate(parameters p,real s,unsigned order) const {
    require(order>=2 && order<=1024,"Expected QED vertex order between 2 and 1024");
    require(p.photon_mass>0 || s==0,"A nonzero transfer needs a soft regulator for F1");
    triangle density(*this,p,s);
    // Fejer's first rule on [0,1]. Both nodes avoid the soft corner.
    // x=t u, y=t(1-u) gives the Jacobian t.
    std::vector<std::pair<R,R>> nodes;
    for (unsigned i=0;i<order;++i) {
        const R angle=pi*(i+.5L)/order;
        R w=1;
        for (unsigned j=1;j<=order/2;++j) w-=2*std::cos(2*j*angle)/(4*j*j-1);
        nodes.emplace_back((1-std::cos(angle))/2,w/order);
    }
    std::array<C,2> out{};
    for (auto [t,wt]:nodes) for (auto [u,wu]:nodes) {
        const auto at=density(t*u,t*(1-u));
        for (unsigned j=0;j<2;++j) out[j]+=t*wt*wu*at[j];
    }
    return out;
}
} // namespace hepcat::qed_loop
