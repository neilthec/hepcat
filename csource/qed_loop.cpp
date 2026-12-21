#include "qed_loop.hpp"
#include "validation_numeric.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>

namespace hepcat::qed_loop {
namespace {
using weights = std::array<real,4>;
using validation::evaluate_scalar;
constexpr real pi = 3.141592653589793238462643383279502884L;
constexpr real eps = std::numeric_limits<real>::epsilon();
constexpr value I{0,1};
constexpr real sq(real x) { return x*x; }

void require(bool ok, const char* reason) {
    if (!ok) throw std::invalid_argument(reason);
}

const model_vertex& row(const model& m, const std::vector<std::string>& legs) {
    require(!m.is_feynman(), "A constructive QED model is required");
    const auto& rows = m.vertices();
    auto it = std::find_if(rows.begin(), rows.end(), [&](const auto& r) {return r.legs==legs;});
    require(it!=rows.end(), "Missing ordered QED input");
    return *it;
}

real cubic_charge_squared(const model& m, parameters p) {
    const auto& a = m.algebra();
    const auto pars = validation::model_parameters(m,{{"Me",p.mass},{"EE",p.charge}});
    // Certify the minimal emission. Each helicity carries sqrt(2) from
    // the normalized polarization dyad. Keep the two signs until closing.
    real g[2]{};
    for (int i : {0,1}) {
        const auto& v = row(m,{"e","E",i?"A.-":"A.+"});
        const Node& expr = a.node(v.expression);
        require(expr.head=="Times" && expr.args.size()==2,"Expected a minimal three-point product");
        bool link=false, bracket=false;
        for (Id id:expr.args) {
            const Node& f=a.node(id);
            if (f.head=="SpinorChain" && f.args.size()==2) {
                bracket=true;
                for(int j:{0,1}) {
                    const Node& end=a.node(f.args[j]);
                    bracket &= end.head=="Spinor" && end.args.size()==3 &&
                        a.node(end.args[0]).head=="\"Spin\"" &&
                        a.node(end.args[1]).head==(i?"\"Square\"":"\"Angle\"") &&
                        a.leg(end.args[2])==j+1;
                }
            } else {
                auto start=f.head.find_last_of(char(96));
                auto name=f.head.substr(start==std::string::npos?0:start+1);
                link=name==(i?"xTildeFactor":"xFactor") && f.args.size()==2 &&
                    a.leg(f.args[0])==1 && a.leg(f.args[1])==2;
            }
        }
        require(link && bracket,"Unsupported QED three-point structure");
        auto factor=evaluate_scalar(a,v.factor,pars);
        require(std::abs(factor.imag())<64*eps && std::isfinite(factor.real()),"Non-real QED charge");
        g[i]=factor.real()/std::sqrt(2.L);
    }
    require(std::abs(g[0]-g[1])<=128*eps*std::abs(g[0]),"Inconsistent chiral couplings");
    return g[0]*g[1];
}

// Expand just the eight current coefficients of the open four-fermion
// row. A monomial carries one inverse photon pole and one bracket of each
// chirality. Do not put the two forward legs on shell before separating poles.
struct term {
    int pole=0, angle=0, square=0; // ordered pairs encoded as 10*i+j
    real coefficient=1;
};
int merge(int a,int b) {
    require(!a || !b,"Nonminimal current in the four-fermion tree");
    return a+b;
}
std::vector<term> terms(const Algebra& a,Id id,const validation::parameters& pars) {
    const auto& n=a.node(id);
    if(n.head=="Plus" || n.head=="Times") {
        const bool sum=n.head=="Plus";
        std::vector<term> out(sum?0:1);
        for(auto x:n.args) {
            auto next=terms(a,x,pars);
            if(sum) out.insert(out.end(),next.begin(),next.end());
            else {
                std::vector<term> prod;
                for(auto u:out) for(auto v:next)
                    prod.push_back({merge(u.pole,v.pole),merge(u.angle,v.angle),
                        merge(u.square,v.square),u.coefficient*v.coefficient});
                out.swap(prod);
            }
            require(out.size()<=128,"Four-point current expansion is too large");
        }
        return out;
    }
    term part;
    if(n.head=="Power" && n.args.size()==2 && a.node(n.args[0]).head=="PropDen") {
        const auto& d=a.node(n.args[0]);
        require(d.args.size()==2 && a.node(d.args[1]).head=="0" && a.node(n.args[1]).head=="-1",
                "Expected a simple massless pole");
        const auto& mom=a.node(d.args[0]);
        require(mom.head=="Mom" && mom.args.size()==1,"Invalid photon momentum");
        const auto& pair=a.node(mom.args[0]);
        require(pair.head=="Multiparticle" && pair.args.size()==2,"Expected a two-leg momentum");
        int i=a.leg(pair.args[0]),j=a.leg(pair.args[1]);
        if(i>j) std::swap(i,j);
        part.pole=10*i+j;
    } else if(n.head=="SpinorChain") {
        require(n.args.size()==2,"Momentum-dependent current requires a new continuation");
        const auto& l=a.node(n.args[0]);
        const auto& r=a.node(n.args[1]);
        require(l.head=="Spinor" && r.head=="Spinor" && l.args.size()==3 && r.args.size()==3 &&
                l.args[1]==r.args[1] && a.node(l.args[0]).head=="\"Spin\"" && l.args[0]==r.args[0],
                "Expected a same-chirality massive bracket");
        const auto& kind=a.node(l.args[1]).head;
        require(kind=="\"Angle\"" || kind=="\"Square\"","Unknown bracket");
        (kind=="\"Angle\""?part.angle:part.square)=10*a.leg(l.args[2])+a.leg(r.args[2]);
    } else {
        auto c=evaluate_scalar(a,id,pars);
        require(std::abs(c.imag())<=64*eps && std::isfinite(c.real()),"Invalid current coefficient");
        part.coefficient=c.real();
    }
    return {part};
}
std::array<weights,2> open_currents(const model& m,parameters p) {
    const auto& v=row(m,{"e","E","E","e"});
    const auto& a=m.algebra();
    const auto pars=validation::model_parameters(m,{{"Me",p.mass},{"EE",p.charge}});
    const auto overall=evaluate_scalar(a,v.factor,pars);
    require(std::abs(overall.imag())<64*eps,"Invalid exchange normalization");
    std::array<weights,2> channels{};
    for (auto t:terms(a,v.expression,pars)) {
        if(t.pole==34) t.pole=12;
        if(t.pole==24) t.pole=13;
        require(t.pole==12 || t.pole==13,"Expected just the two exchange poles");
        const bool swap=t.pole==13;
        auto orient=[&](int pair) {
            int i=pair/10,j=pair%10;
            if(swap) {
                if(i==2 || i==3) i=5-i;
                if(j==2 || j==3) j=5-j;
            }
            if(i>j) {std::swap(i,j);t.coefficient=-t.coefficient;}
            require((i==1 || i==2) && (j==3 || j==4),"Unexpected spinor pairing");
            return 2*(i-1)+(j-3);
        };
        int i=orient(t.angle);
        require(orient(t.square)==3-i,"Unpaired spinor ends");
        // Before the forward limit, separate s12 and s13. Undo the
        // exchange sign and strip -2 from the ordered bracket product.
        // For s13 the original angle brackets 12,14,32,34 correspond
        // to external ends (angle,angle), (angle,square),
        // (square,angle), (square,square) respectively.
        channels[swap][i]+=(swap?0.5L:-0.5L)*overall.real()*t.coefficient;
    }
    for (int i=0;i<4;++i)
        require(std::abs(channels[0][i]-channels[1][i])<=256*eps*std::abs(channels[0][i]),
                "Exchanging identical charged ends changes the current");
    return channels;
}

// The two entries in a column are spin components in 3+1 dimensions.
// All maps below are 2 by 2, including on a closed cycle.
struct map2 {
    value a,b,c,d;
    map2 adj() const { return {d,-b,-c,a}; }
    value tr() const { return a+d; }
    map2 operator*(const map2& y) const {
        return {a*y.a+b*y.c,a*y.b+b*y.d,c*y.a+d*y.c,c*y.b+d*y.d};
    }
    map2 operator*(real x) const { return {a*x,b*x,c*x,d*x}; }
};
const map2 unit{1,0,0,1};
const map2 basis[] = {unit, {0,1,1,0}, {0,-I,I,0}, {1,0,0,-1}};
map2 insertion(int mu,int i) { return i ? basis[mu] : basis[mu].adj(); }
real overlap(const map2& x,const map2& y) {
    return (x.a*std::conj(y.a)+x.b*std::conj(y.b)+
            x.c*std::conj(y.c)+x.d*std::conj(y.d)).real();
}

// Close 3,4 of the exchanged (s13) tree. The other ordering would
// give a closed one-photon current, which vanishes by charge conjugation.
// After the massive spin sum the inner link is X=m I or X=P_(1-i).
// Equal ends close the two indices of X. Unlike ends cross the indices
// with the two antisymmetric spinor pairings. Restoring the stripped 2,
// the two operations are 2 tr(X) I and -2 adj(X), respectively. Extend
// these same products away from the pole with no longitudinal additions.
struct factors { real a=0,b=0,photon=0; };
factors sew_ends(const weights& exchange,real coupling) {
    factors out;
    for(int i:{0,1}) {
        // Strip m and P_i after closure. In the unit rest chart both
        // stripped links are I. Average the two equivalent choices of i.
        out.b+=exchange[2*i+i]*unit.tr().real();
        out.a-=exchange[2*i+(1-i)]*unit.adj().tr().real()/2;
        // Contract the photon cycle with a null dyad h on both ends.
        // h.h = 0 eliminates all metric terms, h.q = 1. The two
        // momentum links give -x(1-x) and the closed line gives -1.
        const map2 h{2,0,0,0};
        const auto f=i?h:h.adj();
        out.photon+=coupling*(unit*f*unit*f).tr().real();
    }
    return out;
}

// Independent two-body spin sums of the open four-fermion currents.
// Work in units sqrt(t)=1 on a cut of invariant t. v^2=1-threshold/t.
struct pair_value { real a=0,b=0; };
pair_value electron_pair(const weights& w,real l,real v) {
    const real u=(1-v)*(1+v), r=(1-l)/(1+l);
    const real energy=(1+r*u)/2, phase=v*std::sqrt(1-r*r*u);
    pair_value sum;
    // Average the two opposite directions. The open density is linear
    // in the intermediate momentum so this integrates its angle exactly.
    // Average over directions and the two chiral choices. Project the
    // external coefficient with half the trace after closing both ends.
    for (int direction:{-1,1}) {
        const real h=direction*phase/2;
        const map2 momentum{energy-h,0,0,energy+h};
        for(int i:{0,1}) {
            // Contract the two massive spin labels first. The mass has
            // been stripped from the equal ends. Phi closes the photon.
            auto link=i?momentum:momentum.adj();
            sum.a-=w[2*i+(1-i)]*link.adj().tr().real()/4;
            sum.b+=w[2*i+i]*unit.tr().real()/2;
        }
    }
    return {phase*sum.a,phase*sum.b};
}

real pair_sum(const weights& w,real v,int probe) {
    // Outgoing pair with opposite three-momenta along z. Multiplying
    // the two spin-column matrices gives the two open spin indices.
    real hi=std::sqrt((1+v)/2),lo=std::sqrt((1-v)/2);
    const map2 root{hi,0,0,lo};
    map2 current[2];
    for(int i:{0,1}) {
        auto u=i?root.adj():root;
        current[i]=(u*insertion(probe,i)*u.adj())*(i?1:-1);
    }
    real sum=0;
    for(int i:{0,1}) for(int j:{0,1})
        sum+=w[2*i+j]*overlap(current[i],current[j]);
    return sum;
}
real photon_pair(const weights& w,real v) {
    // Averaging the three spatial probes equals the full angular
    // average for a fixed probe. The time component must vanish.
    real sum=0;
    for(int j=1;j<=3;++j) sum+=pair_sum(w,v,j);
    return v*sum/3;
}

// Integrate over an interval with endpoint logarithms and square roots.
// Re-evaluate after halving the step, and fail explicitly if unresolved.
template<class F> value integrate(F f,real a=0,real b=1) {
    if(b<=a) return 0;
    value previous{};
    for(int n=8;n<=1024;n*=2) {
        value sum{};
        for(int j=-4*n;j<=4*n;++j) {
            real x=real(j)/n, y=std::exp(-pi*std::abs(std::sinh(x)));
            const real t=y/(1+y);
            const real u=j<=0?a+(b-a)*t:b-(b-a)*t;
            if(u<=a || u>=b) continue;
            sum+=value(f(u))*(y/sq(1+y)*std::cosh(x));
        }
        sum*=(b-a)*pi/n;
        if(!std::isfinite(sum.real()) || !std::isfinite(sum.imag()))
            throw std::runtime_error("Nonfinite one-loop integral");
        if(n>=32 && std::abs(sum-previous)<3.e-11L*(1+std::abs(sum))) return sum;
        previous=sum;
    }
    throw std::runtime_error("One-loop integration did not converge");
}

enum class field { angle_square, like, transverse };

// The direct route. Split at the two real roots of X, so that -i0 is
// explicit. Use factored forms even as the roots coalesce.
value log_moment(field f, real z,real l) {
    const bool photon=f==field::transverse;
    // The photon insertion multiplies a physical 1/s pole. Preserve
    // the first power of s even far below the precision of 1-s/m^2.
    if (photon && std::abs(z)<=.5L)
        return integrate([&](real x) {
            const real t=x*(1-x);
            return -t*std::log1p(-z*t);
        });
    const real top=photon?4:sq(1+l);
    const real low=photon?0:sq(1-l);
    real mid=0,half=0,displace=0;
    if(z>0) {
        mid=(z+(photon?0:l*l-1))/(2*z);
        if(z>=top) half=std::sqrt((z-top)*(z-low))/(2*z);
        else if(z>=low) displace=(top-z)*(z-low)/(4*z);
    }
    auto kernel=[&](real x)->value {
        real y=1-x;
        real X=photon?1-z*x*y:x+y*l*l-z*x*y;
        if(z>=top) X=z*(x-(mid-half))*(x-(mid+half));
        else if(z>0 && z>=low) X=z*sq(x-mid)+displace;
        if(X==0) return {}; // zero-measure rounded quadrature endpoint
        real w=photon?x*y:(f==field::angle_square?y:1);
        return w*value(-std::log(std::abs(X)), X<0?pi:0);
    };
    if(z>=top) {
        const real a=mid-half,b=mid+half;
        return integrate(kernel,0,a)+integrate(kernel,a,b)+integrate(kernel,b,1);
    }
    if(mid>0 && mid<1) return integrate(kernel,0,mid)+integrate(kernel,mid,1);
    return integrate(kernel);
}

// Reconstruct the cut including its real part. t=T/(1-v^2).
// H(z) = integral_T^infty [rho(t)/(t-z-i0) - rho(infinity)/t] dt.
// Split the pole analytically. Neither a numerical i*epsilon nor a cutoff
// on the spectral tail enters. H(0) cancels for the subtracted photon.
template<class F> value dispersive(F rho,real z,real T,real infinity) {
    // The derivative of rho with respect to v is finite at v=1 for
    // both massive densities. Use the limiting divided difference.
    const real step=std::cbrt(eps);
    const real slope=(3*infinity-4*rho(1-step)+rho(1-2*step))/(2*step);
    real v0=z>T ? std::sqrt((z-T)/z) : 0;
    real r0=v0==0 ? 0 : rho(v0);
    auto f=[&](real v) {
        const real u=(1-v)*(1+v),r=rho(v);
        real base=1-v<step*step ? -slope : 2*v*(r-infinity)/u;
        if(z==0) return base;
        if(z==T) return base+2*r/v;
        if(z<T) return base+2*v*r*z/(T-z*u);
        if(std::abs(v-v0)<step*step) {
            const real h=std::min({step,v0/2,(1-v0)/2});
            if(!(h>0)) throw std::runtime_error("Spectral pole too close to endpoint");
            return base+r0/v0+(rho(v0+h)-rho(v0-h))/(2*h);
        }
        return base+2*(v*r-v0*r0)/((v-v0)*(v+v0));
    };
    if(z<=T) return integrate(f);
    require(v0<1,"Invariant too large for spectral precision");
    return integrate(f)+r0*value(std::log((1-v0)/(1+v0)),pi);
}

} // namespace

namespace detail {
// Bare finite electron insertions with a massless internal photon.
// At mu=m the finite field and mass subtractions add 5 and -10.
// Their single infrared poles are kept separately by the tensor backend.
// The transverse coefficient is already subtracted at zero momentum.
coefficients massless_photon_insertion(real z) {
    // The NLO kernel factors out the charge and uses the four equal
    // minimal weights certified by the model check at initialization.
    const auto spin=sew_ends({1,1,1,1},1);
    return {spin.a*log_moment(field::angle_square,z,0)+5.L,
            spin.b*log_moment(field::like,z,0)-10.L,
            spin.photon*log_moment(field::transverse,z,1)};
}
} // namespace detail

two_point::two_point(const model& cubic,const model& catalog,parameters p): p_(p) {
    require(std::isfinite(p.mass) && p.mass>0 && std::isfinite(p.charge) &&
            p.charge!=0 && std::isfinite(p.photon_mass) && p.photon_mass>0 &&
            std::isfinite(p.pv_mass) && p.pv_mass>std::max(p.mass,p.photon_mass) &&
            std::isfinite(p.scale) && p.scale>0,"Invalid QED masses, charge or scale");
    const real coupling=cubic_charge_squared(cubic,p);
    const auto channels=open_currents(catalog,p);
    for(const auto& channel:channels) for(real w:channel)
        require(coupling>0 && std::abs(w-coupling)<=256*eps*coupling,
                "Four-fermion pole and minimal emission couplings disagree");
    const auto spin=sew_ends(channels[1],coupling);
    sewn_={spin.a,spin.b,spin.photon};
    cut_weights_=channels[0];
    require(std::abs(pair_sum(cut_weights_,0.63L,0))<256*eps*coupling,
            "Charged-pair cut violates the Ward identity");
}

coefficients two_point::cut(real s) const {
    require(std::isfinite(s),"Expected a finite invariant");
    const real z=s/sq(p_.mass), l=p_.photon_mass/p_.mass,T=sq(1+l);
    pair_value e{};
    if(z>T) e=electron_pair(cut_weights_,l,std::sqrt((z-T)/z));
    const real photon=z>4?photon_pair(cut_weights_,std::sqrt((z-4)/z)):0;
    return {e.a/(16*pi*pi),e.b/(16*pi*pi),photon/(16*pi*pi)};
}

result two_point::evaluate(real s,method route,spin_scheme scheme) const {
    require(scheme==spin_scheme::dimensional_reduction || scheme==spin_scheme::conventional,
            "Unknown dimensional spin prescription");
    const real m=p_.mass, z=s/sq(m), l=p_.photon_mass/m, R=p_.pv_mass/m;
    const real scale_log=2*std::log(p_.scale/m);
    require(std::isfinite(z) && std::isfinite(scale_log) && std::isfinite(R*R)
        && sq(1+l)>1,"Invariants or regulator beyond numerical range");
    require(route==method::sewing || route==method::dispersion,"Unknown loop method");
    const bool direct=route==method::sewing;
    const real unit_factor=1/(16*pi*pi);
    const factors spin{sewn_[0],sewn_[1],sewn_[2]};
    result res{};
    auto& dim=res.dimensional;
    // Work with invariant ratios z=s/m^2. A' and B' below are z derivatives.
    real slope=0,pv_slope=0;
    auto compute=[&](field f) {
        const bool photon=f==field::transverse, odd=f==field::angle_square;
        const real w=photon?spin.photon:(odd?spin.a:spin.b);
        const real k=photon?1.L/6:(odd?0.5L:1.L);

        auto rho=[&](real mass,real v) {
            if(photon) return photon_pair(cut_weights_,v);
            auto pair=electron_pair(cut_weights_,mass,v);
            return odd?pair.a:pair.b;
        };
        const real pole=direct?w*k:rho(l,1);
        // For Pi, mass denotes the squared charged mass in units of m^2.
        // Taking a square root and squaring again can move the threshold.
        auto T=[&](real mass){return photon?4*mass:sq(1+mass);};
        auto H=[&](real mass,real x) {
            return dispersive([&](real v){return rho(mass,v);},x,T(mass),pole);
        };
        auto moment=[&](real mass, real x) {
            return w*log_moment(f,photon?x/mass:x,mass)-
                   (photon?pole*std::log(mass):0);
        };
        auto base=[&](real mass,real x) {
            if(direct) return moment(mass,x);
            return H(mass,x)-pole*std::log(T(mass));
        };
        // The massless high-energy two-body measure supplies +2 in
        // d=4-2 eps. The transverse angular average contributes -1/3.
        const real tail=direct?0:(photon?5.L/3:2.L);
        // At D_s = 4 - 2 eps, (2-D_s) and D_s multiply the unlike
        // and like links, respectively. Relative to their D_s=4 values
        // this adds -eps and -eps/2 times the respective UV poles.
        // The transverse charged-pair trace is unchanged.
        const real conversion=(scheme==spin_scheme::conventional && !photon)
            ? (odd?-1.L:-0.5L) : 0;
        const real local=pole*(scale_log+tail+conversion);
        // All three prescriptions share the light-mass integral. Only
        // the finite PV check needs an integration at the heavy masses.
        auto regulated=[&](real x,value light) {
            if(photon) return light-2.L*base(R*R,x)+base(2*R*R-1,x);
            return light-base(R,x);
        };
        auto derivative=[&](real mass) {
            if(direct) return w*integrate([&](real x) {
                real y=1-x;
                return (odd?y:1)*x*y/(x*x+mass*mass*y);
            }).real();
            return integrate([&](real v) {
                const real t=T(mass);
                return 2*v*rho(mass,v)*t/sq((t-1)+v*v);
            }).real();
        };
        auto put=[&](coefficients& c,value x){
            (photon?c.Pi:(odd?c.A:c.B))=unit_factor*x;
        };
        put(dim.pole,pole);
        const real ref=photon?0:1;
        const real light_mass=photon?1:l;
        const real light_ref=base(light_mass,ref).real();
        const value light=z==ref?value(light_ref):base(light_mass,z);
        const real finite_ref=light_ref+local;
        const real pv_ref=regulated(ref,light_ref).real();
        auto sub=light-light_ref; // heavy-mass limit after subtraction
        const auto dr=light+local;
        put(dim.finite,dr);
        const auto pv=z==ref?value(pv_ref):regulated(z,light);
        put(res.regulated,pv);
        auto sub_pv=pv-pv_ref;
        if (photon && std::abs(z)<=.5L) {
            // Subtract the spectral kernel at the integrand level. The
            // direct route uses the independent log1p integral above.
            auto difference=[&](real mass) {
                if (direct) return w*log_moment(f,z/mass,mass);
                return integrate([&](real v) {
                    return 2*v*rho(mass,v)*z/(T(mass)-z*(1-v)*(1+v));
                });
            };
            sub=direct?light:difference(1);
            sub_pv=sub-2.L*difference(R*R)+difference(2*R*R-1);
        }
        put(res.pv_subtracted,sub_pv);
        if(photon) {
            dim.delta3_pole=-unit_factor*pole;
            dim.delta3_finite=-unit_factor*finite_ref;
            res.delta3=-unit_factor*pv_ref;
        } else {
            const real d=derivative(l);
            slope+=2*unit_factor*d;
            dim.mass_shift_pole+=unit_factor*m*pole;
            dim.mass_shift_finite+=unit_factor*m*finite_ref;
            dim.delta2_pole+=unit_factor*(odd?pole:0);
            dim.delta2_finite+=unit_factor*((odd?finite_ref:0)+2*d);
            res.mass_shift+=unit_factor*m*pv_ref;
            const real pv_d=d-derivative(R);
            pv_slope+=2*unit_factor*pv_d;
            res.delta2+=unit_factor*((odd?pv_ref:0)+2*pv_d);
        }
        put(dim.on_shell,photon?sub:dr-finite_ref);
        put(res.on_shell,sub);
    };
    compute(field::angle_square);
    compute(field::like);
    compute(field::transverse);
    // The derivative subtraction appears in both structures with
    // opposite signs. At finite PV mass the heavy derivative is retained.
    for(auto* c:{&dim.on_shell,&res.on_shell}) {
        c->A-=slope;
        c->B+=slope;
    }
    res.pv_subtracted.A-=pv_slope;
    res.pv_subtracted.B+=pv_slope;
    return res;
}
} // namespace hepcat::qed_loop
