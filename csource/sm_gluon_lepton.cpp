#include "sm_gluon_lepton.hpp"
#include "sm_gluon_cut.hpp"
#include "sm_symbolic_inputs.hpp"
#include "higgs_decay.hpp"
#include "higgs_triangle.hpp"
#include <limits>

namespace hepcat::sm_loop {
namespace {
using R=long double;
using C=std::complex<R>;
// Spacelike simplex moments. The closed form follows from integrating
// 1/(1-r*x*y) in y and differentiating r*I0. For r near zero use
// integral (x*y)^n = (n!)^2/(2n+2)! to avoid subtracting nearly equal
// numbers in Ixy = (I0-1/2)/r.
struct real_moments {R one,xy;};
real_moments spacelike(R r) {
    if (r<-.125L) {
        const auto a=std::asinh(std::sqrt(-r)/2);
        const auto one=-2*a*a/r;
        return {one,(one-.5L)/r};
    }
    R term=1.L/24,xy=term;
    for (unsigned n=2;std::abs(term)>std::numeric_limits<R>::epsilon()*std::abs(xy);++n) {
        term*=r*n*n/((2*n+1)*(2*n+2));
        xy+=term;
    }
    return {.5L+r*xy,xy};
}

void check(const std::array<int,4>& h) {
    for (unsigned i=0;i<4;++i) {
        const int spin=i<2?2:1;
        if (h[i]!=-spin && h[i]!=spin) throw std::invalid_argument("Use doubled physical helicities");
    }
}
}

struct gluon_leptons::data {
    struct term {Id mass,h,z;};
    Algebra a;
    std::vector<term> cycles;
    std::vector<std::string> masses;
    std::array<Id,4> same{};
    Id zero,mass,elastic;
    model sm;
    // Evaluate the two sewn scalar coefficients with the same inputs and
    // anomaly check in the timelike and spacelike physical regions.
    struct factors {C h{},z{}; R mass;};
    factors coefficients(R s,const ew_inputs&,R alpha,unsigned order) const;

    data(const model& table,const std::string& lepton):sm(table) {
        const auto& f=sm.particle(lepton);
        if (f.spin2!=1 || f.color!=1 || lepton.empty() || lepton[0]<'a' || lepton[0]>'z')
            throw std::invalid_argument("Use a model-1 lepton field");
        const symbolic::inputs d(sm,a);
        const auto s=a.atom("LoopS"),one=a.integer(1),half=a.exact(mpq_class(1,2));
        zero=a.integer(0);
        mass=d.mass(lepton);
        masses={"0","0",f.mass,f.mass};
        const auto diff=[&](const model_particle& field) {
            auto [l,r]=d.coupling(field,field,"Z");
            return a.add({l,a.mul({a.integer(-1),r})});
        };
        const auto zf=diff(f);
        // With m=0 the open current is conserved and has no Yukawa end.
        if (mass==zero) {same.fill(zero);elastic=zero;return;}
        const auto yf=d.coupling(f,f,"h").first;
        const auto xy=a.mul({a.call("LoopX",{one}),a.call("LoopX",{a.integer(2)})});
        const auto hweight=a.add({one,a.mul({a.integer(-4),xy})});
        std::vector<Id> hs,zs,ht,zt;
        const auto t=a.atom("LoopT");
        // The two orientations cancel the vector bracket. On the axial
        // branch only the total momentum survives. Its contraction cancels
        // the Z denominator before evaluation, even at s=MZ^2.
        for (const auto& name:sew_higgs_cycles(sm,"gg").fermions) {
            const auto& q=sm.particle(name);
            const auto [g,r]=d.coupling(q,q,"G.+");
            const auto [y,u]=d.coupling(q,q,"h");
            const auto m=d.mass(name);
            if (g!=r || y!=u || m==zero || q.color!=3)
                throw std::invalid_argument("Expected massive color triplets with vector emission");
            // 4 T_R g_s^2 / (16 pi^2), including both orientations.
            const auto norm=a.mul({a.exact(mpq_class(1,8)),a.pow(g,2),a.pow(a.atom("Pi"),-2)});
            const auto h=normalize_parameter_powers(a,a.mul({norm,y,yf,a.pow(m,-1)}));
            const auto z=normalize_parameter_powers(a,a.mul({norm,diff(q),zf,mass,a.pow(d.mass("Z"),-2)}));
            cycles.push_back({m,h,z});
            auto moment=[&](Id invariant, Id weight) {
                const auto inv=a.pow(a.add({one,a.mul({a.integer(-1),invariant,xy,a.pow(m,-2)})}),-1);
                return a.call("LoopSimplex",{a.integer(3),a.mul({weight,inv})});
            };
            hs.push_back(a.mul({h,moment(s,hweight)}));
            zs.push_back(a.mul({z,moment(s,one)}));
            ht.push_back(a.mul({h,moment(t,hweight)}));
            zt.push_back(a.mul({z,moment(t,one)}));
        }
        // A crossed fermion changes the scalar spin sum to 4m^2-t
        // and the axial spin sum to -t. The transverse gluon sums are
        // orthogonal. Crossing changes the initial average 256 -> 32.
        const auto minus_t=a.mul({a.integer(-1),t});
        const auto scalar=a.mul({t,a.add(ht),a.pow(a.add({a.pow(d.mass("h"),2),minus_t}),-1)});
        elastic=a.add({a.mul({a.add({a.mul({a.integer(4),a.pow(mass,2)}),minus_t}),a.pow(scalar,2)}),
                       a.mul({minus_t,a.pow(a.add(zt),2)})});
        auto root=[&](Id x) {return a.call("Power",{x,half});};
        auto sub=[&](Id m,int k) {return a.add({s,a.mul({a.integer(-k),a.pow(m,2)})});};
        const auto h=a.mul({s,root(sub(mass,4)),a.pow(sub(d.mass("h"),1),-1),a.add(hs)});
        const auto z=a.mul({root(s),a.add(zs)});
        for (int i:{-1,1}) for (int j:{-1,1})
            same[(i>0)*2+(j>0)]=a.add({a.mul({a.integer(j),h}),a.mul({a.integer(i),z})});
    }
};

gluon_leptons::gluon_leptons(const model& sm,const std::string& name)
    :d(std::make_shared<data>(sm,name)) {}
amp_expression gluon_leptons::amplitude(std::array<int,4> h) const {
    check(h);
    const auto v=h[0]!=h[1] || h[2]!=h[3]?d->zero:d->same[(h[0]>0)*2+(h[2]>0)];
    return {d->a,v,d->masses};
}
amp_expression gluon_leptons::elastic_squared_formula() const {
    return {d->a,d->elastic,{d->masses[0],d->masses[2],d->masses[1],d->masses[3]}};
}
gluon_lepton_result gluon_leptons::evaluate(R energy,unsigned order) const {
    return evaluate(energy,model_ew_inputs(d->sm),model_alpha_s(d->sm),order);
}
gluon_lepton_result gluon_leptons::evaluate(R energy,const ew_inputs& in,R alpha,unsigned order) const {
    if (!(energy>0 && std::isfinite(energy))) throw std::invalid_argument("Invalid energy");
    if (d->mass==d->zero) return {};
    const auto f=d->coefficients(energy*energy,in,alpha,order);
    const R m=f.mass,s=energy*energy;
    if (energy<2*m || energy==in.mh) throw std::domain_error("Below threshold or on the stable Higgs pole");
    gluon_lepton_result out{f.h,f.z};
    out.scalar*=s*std::sqrt((energy-2*m)*(energy+2*m))/((energy-in.mh)*(energy+in.mh));
    out.axial*=C(0,energy);
    return out;
}
gluon_leptons::data::factors gluon_leptons::data::coefficients(
        R s,const ew_inputs& in,R alpha,unsigned order) const {
    validation::parameters values;
    for (const auto& [name,value]:symbolic::bindings(sm,in,alpha)) values[name]=value;
    auto get=[&](Id k) {
        auto x=validation::evaluate_scalar(a,k,values);
        if (x.imag()!=0 || !std::isfinite(x.real())) throw std::domain_error("Invalid triangle coupling");
        return x.real();
    };
    factors out{};
    out.mass=get(mass);
    R sum=0,scale=0,subtracted=0;
    bool small=true;
    for (const auto& q:cycles) {
        const R mq=get(q.mass),z=get(q.z),r=s/(mq*mq);
        if (s>0) {
            const auto j=integrate_triangle(r,order);
            out.h+=get(q.h)*(j.one-4.L*j.xy);
            out.z+=z*j.one;
        } else {
            const auto j=spacelike(r);
            out.h+=get(q.h)*(j.one-4.L*j.xy);
            out.z+=z*j.one;
            subtracted+=z*r*j.xy;
            small=small && r>=-.125L;
        }
        sum+=z;
        scale+=std::abs(z);
    }
    // Remove the common I0(0) term analytically only for an anomaly-free
    // sum. This preserves precision as the momentum transfer goes to zero.
    if (std::abs(sum)>1e-13L*scale) throw std::domain_error("Unbalanced axial charge");
    if (s<=0 && small) out.z=subtracted;
    return out;
}
R gluon_leptons::elastic_squared(R t) const {
    if (!(std::isfinite(t) && t<=0)) throw std::invalid_argument("Expected spacelike gluon transfer");
    if (d->mass==d->zero || t==0) return 0;
    const auto in=model_ew_inputs(d->sm);
    const auto f=d->coefficients(t,in,model_alpha_s(d->sm),0);
    const R ratio=t/(t-in.mh*in.mh);
    return (4*f.mass*f.mass-t)*ratio*ratio*std::norm(f.h)-t*std::norm(f.z);
}
C gluon_lepton_result::helicity(std::array<int,4> h) const {
    check(h);
    if (h[0]!=h[1] || h[2]!=h[3]) return {};
    return R(h[2])*scalar-C(0,h[0]/2)*axial;
}
R gluon_lepton_result::averaged() const {
    return (std::norm(scalar)+std::norm(axial))/8;
}
} // namespace hepcat::sm_loop
