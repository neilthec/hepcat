#include "sm_gluon_loop.hpp"
#include "sm_gluon_box.hpp"
#include "validation_color.hpp"
#include <algorithm>
#include "sm_symbolic_inputs.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>

namespace hepcat::sm_loop {
namespace {
using R=long double;
using C=std::complex<R>;

void require(bool ok,const char* reason) {
    if (!ok) throw std::invalid_argument(reason);
}

void check_legs(const std::vector<color_leg>& legs) {
    require(legs.size()>1,"Supply at least two massless colored legs");
    for (auto rep:legs)
        require(rep==color_leg::fundamental || rep==color_leg::adjoint,
                "Unsupported color representation");
}

// Verify both cubic spinor seeds and the common coupling, independently
// of flavors selected as active in a particular massless calculation.
Id strong_coupling(const model& sm,Algebra& a) {
    const symbolic::inputs in(sm,a);
    const auto& particles=sm.particles();
    const auto octet=[](const model_particle& p) {
        return p.spin2==2 && p.mass=="0" && p.color==8;
    };
    require(std::count_if(particles.begin(),particles.end(),octet)==1,
            "Expected one massless octet species");
    const auto& adj=*std::find_if(particles.begin(),particles.end(),octet);
    const auto& src=sm.algebra();
    Id g=a.integer(0);
    for (const auto& p:sm.particles()) if (p.spin2==1 && p.color==3) {
        for (const auto& h:{adj.name,adj.antiname}) {
            const auto [l,r]=in.coupling(p,p,h);
            require(l==r && l!=a.integer(0) && (g==a.integer(0) || g==l),"Expected a common vector coupling");
            g=l;
        }
    }
    require(g!=a.integer(0),"Missing fundamental fermion coupling");
    const auto root=a.call("Power",{a.integer(2),a.exact(mpq_class(1,2))});
    for (bool angle:{true,false}) {
        const std::string h=angle?adj.antiname:adj.name, other=angle?adj.name:adj.antiname;
        auto spin=[&](int i){
            return a.call("Spinor",{a.atom("\"Helicity\""),a.atom(angle?"\"Angle\"":"\"Square\""),
                                     a.integer(i)});
        };
        auto bracket=[&](int i,int j){return a.call("SpinorChain",{spin(i),spin(j)});};
        const Id cubic=a.mul({a.pow(bracket(1,2),3),a.pow(a.mul({bracket(2,3),bracket(3,1)}),-1)});
        unsigned found=0;
        for (const auto& v:sm.vertices()) if (v.legs==std::vector<std::string>{h,h,other}) {
            require(!v.pending_constructive_derivation && a.parse(src.format(v.expression))==cubic &&
                    a.parse(src.format(v.factor))==a.mul({root,g}),"Unsupported gluon spinor seed");
            ++found;
        }
        require(found==1,"Missing or ambiguous gluon spinor seed");
    }
    return g;
}

// B(1-e,1-e) = 1+2e and B(2-e,2-e) = (1+5e/3)/6 through O(e).
// For the regular kernel a + (b+e c) z(1-z), the first moment includes c.
struct cut_weights {
    int a,b,c;
    int zeroth_times_six() const { return 6*a+b; }
    int first_times_eighteen() const { return 36*a+5*b+3*c; }
};
// Express the squared helicity weights as polynomials in w=z(1-z).
// p_n = z^n+(1-z)^n = p_(n-1)-w p_(n-2). Up to p_4 three slots suffice.
constexpr std::array<int,3> symmetric_powers(unsigned n) {
    if (n<2) return {n==0?2:1,0,0};
    const auto x=symmetric_powers(n-1), y=symmetric_powers(n-2);
    return {x[0],x[1]-y[0],x[2]-y[1]};
}
constexpr auto p2=symmetric_powers(2), p4=symmetric_powers(4);
// (1+p_4)/(2w) - 1/w removes both soft endpoints after Bose symmetry.
// In p_2 the transverse w term alone acquires the factor 1/(1-e).
static_assert(p4[0]==1 && p4[1]%2==0 && p4[2]%2==0 && p2[2]==0);
constexpr cut_weights gluon{p4[1]/2,p4[2]/2,0}, fermion{p2[0],p2[1],p2[1]};

struct symbols {
    Algebra a;
    std::vector<std::string> masses;
    explicit symbols(std::size_t n=2) : masses(n,"0") {}
    Id ca=a.atom("CA"), flavors=a.mul({a.atom("nf"),a.atom("TR")});
    Id rat(int n,int d) {
        mpq_class q(n,d);
        q.canonicalize();
        return a.exact(q);
    }
    Id moment(bool first) {
        auto weight=[&](cut_weights w){
            return first?rat(w.first_times_eighteen(),18):rat(w.zeroth_times_six(),6);
        };
        return a.add({a.mul({ca,weight(gluon)}),a.mul({flavors,weight(fermion)})});
    }
    amp_expression result(Id id) { return {a,id,masses}; }
};
} // namespace

gluon_cut transverse_gluon_cut(R z,C phase,unsigned nc) {
    require(nc>1,"SU(N) needs N at least two");
    require(z>0 && z<1,"The splitting fraction must be strictly inside (0,1)");
    require(std::abs(std::norm(phase)-1)<1.e-12L,"Expected a unit spinor phase");
    const R t=1-z, w=z*t;
    // Common sqrt(2) g_s and the scalar collinear singularity are stripped.
    // Sew equal daughter helicities on the two sides of the cut. Only the
    // two opposite-helicity states can flip a gluon parent.
    const std::array<C,4> plus{1,z*z*phase,t*t*phase,0};
    const std::array<C,4> minus{0,t*t*std::conj(phase),z*z*std::conj(phase),1};
    const std::array<C,2> qplus{z*phase,-t*phase};
    const std::array<C,2> qminus{-t*std::conj(phase),z*std::conj(phase)};
    auto contract=[](const auto& left,const auto& right,R factor) {
        gluon_density r{};
        for (std::size_t i=0;i<left.size();++i) {
            r.diagonal+=std::norm(left[i]);
            r.plus_minus+=left[i]*std::conj(right[i]);
        }
        r.diagonal*=factor;
        r.plus_minus*=factor;
        return r;
    };
    return {contract(plus,minus,nc/w),contract(qplus,qminus,.5L)};
}

gluon_moments integrated_gluon_cut(unsigned nf,unsigned nc) {
    require(nc>1,"SU(N) needs N at least two");
    const R ca=nc, f=nf*.5L;
    return {(ca*gluon.zeroth_times_six()+f*fermion.zeroth_times_six())/6,
            (ca*gluon.first_times_eighteen()+f*fermion.first_times_eighteen())/18};
}

gluon_cut_formula symbolic_gluon_cut(const model& sm) {
    symbols s;
    auto& a=s.a;
    const Id g=strong_coupling(sm,a);
    const auto u=a.integer(1), z=a.atom("z"), t=a.add({u,a.mul({a.integer(-1),z})});
    const auto w=a.mul({z,t}), rho=a.atom("rho"), tr=a.atom("TR");
    const auto gg=a.mul({s.ca,a.add({u,a.pow(z,4),a.pow(t,4)}),a.pow(w,-1)});
    const auto qq=a.mul({tr,a.add({a.pow(z,2),a.pow(t,2)})});
    const auto gg_flip=a.mul({a.integer(2),s.ca,w,rho});
    const auto qq_flip=a.mul({a.integer(-2),tr,w,rho});
    const auto d=a.add({u,a.mul({a.integer(-1),a.atom("eps")})});
    // Keep the polarization average inside the D-dimensional moment.
    const auto regular=a.add({a.mul({s.ca,a.add({a.integer(gluon.a),a.mul({a.integer(gluon.b),w})})}),
        a.mul({s.flavors,a.add({a.integer(fermion.a),a.mul({a.integer(fermion.b),w,a.pow(d,-1)})})})});
    const auto zeroth=s.moment(false), first=s.moment(true);
    const auto beta=a.mul({a.integer(-2),zeroth});
    const auto delta=a.mul({s.rat(1,16),zeroth,a.pow(g,2),a.pow(a.atom("Pi"),-2)});
    return {s.result(gg),s.result(gg_flip),s.result(qq),s.result(qq_flip),s.result(regular),
            s.result(zeroth),s.result(first),s.result(beta),s.result(delta)};
}

virtual_poles massless_virtual_poles(const std::vector<color_leg>& legs,
                                    const std::vector<color_exchange>& pairs,
                                    R mu2,unsigned nf,unsigned nc) {
    check_legs(legs);
    require(std::isfinite(mu2) && mu2>0,"Expected a positive squared scale");
    const R g=-integrated_gluon_cut(nf,nc).zeroth/nc;
    const auto n=legs.size();
    require(pairs.size()==n*(n-1)/2,"Supply one color action for each unordered pair");
    std::vector<bool> seen(pairs.size());
    auto ratio=[&](unsigned i){return legs[i]==color_leg::adjoint?g:1.5L;};
    const R pi=std::acos(-1.L);
    virtual_poles p{};
    for (const auto& pair:pairs) {
        auto [i,j,s,c]=pair;
        require(i<n && j<n && i!=j,"Invalid color pair");
        if (i>j) std::swap(i,j);
        const auto index=std::size_t(j)*(j-1)/2+i;
        require(!seen[index],"Repeated color pair");
        seen[index]=true;
        require(std::isfinite(s) && s!=0,"Singular or invalid pair invariant");
        require(std::isfinite(c.real()) && std::isfinite(c.imag()),"Invalid color action");
        // The eikonal integral gives (mu^2/(-s-i0))^eps / eps^2.
        // Share each external collinear correction between its spectators.
        const C logarithm{std::log(mu2)-std::log(std::abs(s)),s>0?pi:0};
        p.double_pole+=c;
        p.single_pole+=c*(logarithm+(ratio(i)+ratio(j))/2);
    }
    return p;
}

virtual_pole_formula symbolic_massless_virtual_poles(const std::vector<color_leg>& legs) {
    check_legs(legs);
    symbols s(legs.size());
    auto& a=s.a;
    auto ratio=[&](color_leg rep) {
        if (rep==color_leg::fundamental) return s.rat(3,2);
        return a.mul({a.integer(-1),s.moment(false),a.pow(s.ca,-1)});
    };
    std::vector<Id> leading,subleading;
    for (std::size_t i=0;i<legs.size();++i) for (std::size_t j=i+1;j<legs.size();++j) {
        const auto pair=std::to_string(i+1)+"x"+std::to_string(j+1);
        const auto c=a.atom("T"+pair);
        const auto denom=a.add({a.mul({a.integer(-1),a.atom("s"+pair)}),
                                a.mul({a.integer(-1),a.atom("I"),a.atom("delta")})});
        const auto log=a.call("Log",{a.mul({a.atom("mu2"),a.pow(denom,-1)})});
        const auto coll=a.mul({s.rat(1,2),a.add({ratio(legs[i]),ratio(legs[j])})});
        leading.push_back(c);
        subleading.push_back(a.mul({c,a.add({log,coll})}));
    }
    return {s.result(a.add(leading)),s.result(a.add(subleading))};
}


// In the color-ordered primitive tr(Ta Tb)=delta_ab. HEPCAT uses
// tr(ta tb)=delta_ab/2, so each occurrence of T supplies sqrt(2).
// Resolve the adjoint action on a fundamental and a dual line. Every
// dual insertion acts from the right, in reverse order with a minus.
namespace {
Id ordered_ring(Algebra& a,const std::vector<Id>& order,unsigned nf) {
    const unsigned n=order.size();
    if (n<2 || n>16 || n%2) throw std::invalid_argument("Unsupported color trace size");
    auto trace=[&](std::vector<Id> indices) {
        if (indices.empty()) return a.integer(3);
        if (indices.size()==1) return a.integer(0);
        auto first=std::min_element(indices.begin(),indices.end());
        std::rotate(indices.begin(),first,indices.end());
        return a.call("ColorTrace",indices);
    };
    std::vector<Id> terms;
    for (unsigned mask=0;mask<(1u<<n);++mask) {
        std::vector<Id> left,right;
        for (unsigned i=0;i<n;++i) ((mask>>i)&1u?right:left).push_back(order[i]);
        std::reverse(right.begin(),right.end());
        terms.push_back(a.mul({a.exact(mpq_class(right.size()%2?-1:1,2)),trace(left),trace(right)}));
    }
    terms.push_back(a.mul({a.integer(-long(nf)),trace(order)}));
    return a.mul({a.pow(a.integer(2),int(n/2)),a.add(terms)});
}
R color_square(Algebra& a,Id color,unsigned n) {
    using namespace validation_detail;
    const std::vector<int> reps(n,8);
    color_flows total;
    for (const auto& term:color_polynomial(a).split(color,&a)) {
        mpq_class coeff;
        if (!a.number(a.mul(term.coefficients),coeff))
            throw std::logic_error("Nonrational color coefficient");
        const auto flows=color_network(a,reps,term.tensors).flows(reps);
        if (!flows) throw std::logic_error("Unresolved trace");
        for (const auto& [key,value]:*flows) total[key]+=value*coeff;
    }
    const auto norm=color_overlap(total,total,n);
    if (norm.imag()!=0 || norm.real()<0) throw std::logic_error("Invalid color norm");
    return norm.real().get_d();
}
} // namespace

R gluon_scattering::square(R alpha_s) const {
    require(alpha_s>=0 && std::isfinite(alpha_s),"Invalid strong coupling");
    return std::pow(4*std::acos(-1.L)*alpha_s,4)*color_norm*primitive_square;
}
gluon_scattering sew_gluon_scattering(const model& sm,unsigned nf,int h) {
    Algebra a(&sm.algebra());
    const auto g=strong_coupling(sm,a);
    const auto finite=same_helicity_box(h).finite;
    const auto primitive=validation_detail::import_expression(a,finite);
    // The four-leg equal-helicity phase is permutation invariant by
    // momentum conservation. Sum the color tensors before squaring.
    std::vector<Id> order,terms;
    for (int j=1;j<=4;++j) order.push_back(a.call("ColorIndex",{a.integer(j)}));
    std::sort(order.begin()+1,order.end());
    do {
        terms.push_back(ordered_ring(a,order,nf));
    } while (std::next_permutation(order.begin()+1,order.end()));
    const auto color=a.add(terms);
    const auto expr=a.mul({a.pow(g,4),color,primitive});
    const std::vector<std::string> masses(4,"0");
    return {{a,color,masses},{a,expr,masses},color_square(a,color,4),same_helicity_box_squared(h)};
}

} // namespace hepcat::sm_loop
