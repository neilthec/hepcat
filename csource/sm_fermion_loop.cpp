// Open fermion two-point products from the same two-component spin sums
// used on the closed EW cycles. The input is only the elementary SM table.
#include "sm_fermion_loop.hpp"
#include "sm_weak_sewing.hpp"
#include "higgs_top.hpp"
#include "higgs_zgamma_fermion.hpp"
#include "loop_sewing.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>

namespace hepcat::sm_loop {
namespace {
using R=long double;
using F=ew_function;
using T=ew_term;
using sector=fermion_sector;
constexpr R pi=3.141592653589793238462643383279502884L;
void require(bool ok,const char* message) {
    if (!ok) throw std::invalid_argument(message);
}
R sq(R a) {return a*a;}
T operator+(T a,T b) {return {a.uv+b.uv,a.ir+b.ir,a.finite+b.finite};}
T operator*(R k,T a) {return {k*a.uv,k*a.ir,k*a.finite};}
T real_part(T a) {return {a.uv,a.ir,a.finite.real()};}
F operator+(F a,F b) {return {a.value+b.value,a.slope+b.slope};}
F operator*(R k,F a) {return {k*a.value,k*a.slope};}
F operator-(F a,F b) {return a+(-1)*b;}
F times_s(R s,F a) {return {s*a.value,a.value+s*a.slope};}

// The two contractions of the open ends give -2 adj(Q) and 2 tr(m I) I.
// With the dimensionally continued spin sum their coefficients become
// 2-D and D. Keep the products of (D-4) with the poles, even at a soft pole.
F dim(F a) {
    F out=4*a;
    out.value.finite-=2*(a.value.uv+a.value.ir);
    out.slope.finite-=2*(a.slope.uv+a.slope.ir);
    return out;
}

bool selected(sector wanted,sector term) {
    if (wanted==sector::full) return true;
    if (wanted==sector::electroweak) return term!=sector::qcd;
    return term==wanted;
}
} // namespace

fermion_loop::fermion_loop(const model& sm,ew_inputs in,R alpha_s):mu2(sq(in.scale)) {
    require(!sm.is_feynman() && !sm.has_sewing_flags(),"Expected the elementary constructive SM");
    for (R r:{in.mz,in.mw,in.mh,in.scale,in.alpha})
        require(r>0 && std::isfinite(r),"Invalid mass, scale or coupling");
    require(in.mz>in.mw && std::isfinite(alpha_s) && alpha_s>=0,"Invalid weak angle or strong coupling");
    const R cw=in.mw/in.mz,sw=std::sqrt((1-cw)*(1+cw));
    const vacuum_parameters weak{in.scale,in.alpha,alpha_s,in.mz,in.mw};
    constexpr const char* names[]={"t","b","c","s","u","d","e","m","l"};
    for (unsigned i=0;i<in.masses.size();++i) {
        require(in.masses[i]>=0 && std::isfinite(in.masses[i]),"Invalid fermion mass");
        fields[names[i]].mass=in.masses[i];
    }
    for (const auto& f:sm.particles())
        if (f.spin2==1 && f.mass=="0") fields[f.name].mass=0;

    // The first corner takes f. Read the *incoming* boson label there,
    // including the case where it is the conjugate of the first link.
    const loop_sewing::planner builder(sm);
    for (auto& item:fields) {
        const auto& name=item.first;
        auto& data=item.second;
        const auto& external=sm.particle(name);
        builder.for_each_cycle({name,external.antiname},[&](const loop_sewing::cycle& cycle) {
            require(cycle.corners.size()==2 && cycle.symmetry_divisor==1 && !cycle.closed_fermion,
                    "Expected an open fermion paired with one boson");
            auto first=cycle.corners.back().next;
            auto other=builder.conjugate(cycle.corners.front().next);
            if (sm.particle(first).spin2!=1) std::swap(first,other);
            const auto& partner=sm.particle(first);
            const auto& boson=sm.particle(other);
            require(first==partner.antiname && partner.spin2==1 && partner.color==external.color,
                    "Unmatched external fermion line");
            const R mass=fields.at(partner.name).mass;
            R weight=in.alpha/(4*pi),b=0,l=0,r=0;
            sector kind=sector::weak;
            bool scalar=false;
            if (boson.name=="W+") {
                b=sq(in.mw);
                l=sewing_detail::left_vertex(sm,external,partner,other,weak);
                const R back=sewing_detail::left_vertex(sm,partner,external,builder.conjugate(other),weak);
                require(std::abs(l-back)<=128*std::numeric_limits<R>::epsilon()*std::abs(l),
                        "Conjugate charged currents disagree");
            } else {
                require(partner.name==name,"Unexpected flavor-changing neutral current");
                if (boson.name=="Z") {
                    b=sq(in.mz);
                    if (external.mass=="0") l=sewing_detail::left_vertex(sm,external,external,"Z",weak);
                    else {
                        const auto z=neutral_current(sm,name,in.mz,in.mw);
                        l=z.vector_charge+z.axial_charge;
                        r=z.vector_charge-z.axial_charge;
                    }
                } else if (boson.name=="h") {
                    if (!mass) return true;
                    scalar=true;
                    b=sq(in.mh);
                    const auto y=higgs_fermion_couplings(sm,name,in.mh,mass);
                    l=r=y.yukawa_over_sm*mass/(2*in.mw*sw);
                } else if (boson.name=="A.+") {
                    kind=sector::qed;
                    l=r=minimal_vector_charge(sm,name,false);
                } else if (boson.name=="G.+") {
                    kind=sector::qcd;
                    const R n=external.color;
                    require(n==3,"Expected a fundamental quark");
                    weight=alpha_s/(4*pi)*(n*n-1)/(2*n);
                    l=r=minimal_vector_charge(sm,name,true);
                } else throw std::invalid_argument("Unsupported fermion sewing product");
            }
            if (weight) data.terms.push_back({kind,scalar,mass,b,weight*l*l,weight*r*r,weight*l*r});
            return true;
        });
        require(!data.terms.empty(),"No external fermion products");
    }
}

const fermion_loop::species& fermion_loop::get(const std::string& field) const {
    const auto it=fields.find(field);
    if (it==fields.end()) throw std::invalid_argument("Expected an SM particle label for a quark or lepton");
    return it->second;
}

fermion_self_energy fermion_loop::self_energy(const std::string& field,R s,sector which) const {
    require(std::isfinite(s),"Expected a finite squared invariant");
    fermion_self_energy out{};
    for (const auto& c:get(field).terms) {
        if (!selected(which,c.sector)) continue;
        const R a=sq(c.m),b=c.b;
        F momentum{},like{};
        if (!s && !a && !b) {
            // The scaleless integral is zero before separating the poles.
            // Preserve its two labels for cancellation with vertex terms.
            momentum.value={-1,1,0};
            out.slope_defined=false;
        } else {
            const auto moments=sewing_detail::bubble_moments(a,b,s,mu2);
            const F& B=moments[0];
            const F& Q=moments[1]; // q averages to x p for q+k=p
            if (c.higgs) {
                // The scalar pairs the two ends without interchanging them.
                // Its relative sign is opposite to the open vector pairing.
                momentum=(-1)*Q;
                like=(-1)*B;
            } else {
                momentum=2*Q-dim(Q);
                like=dim(B);
                if (b) {
                    // Massive spin sum, with the determinant reduced on its
                    // cut before continuing k. Subtract k adj(q) k / b
                    // on a momentum end and k adj(k) / b on a mass end.
                    // k adj(q) k = (s-q^2) k - k^2 p. Cancelling q^2-a
                    // leaves an odd integral, cancelling k^2-b leaves A(a).
                    const F tad=a ? F{{a,0,a*(1+std::log(mu2/a))},{}} : F{};
                    const F pinched=B+(1/b)*tad;
                    momentum=momentum+pinched-(1/b)*times_s(s-a,B-Q);
                    like=like-pinched;
                }
            }
        }
        out.left=out.left+c.ll*momentum;
        out.right=out.right+c.rr*momentum;
        out.scalar=out.scalar+(c.lr*c.m)*like;
    }
    return out;
}

fermion_constants fermion_loop::on_shell(const std::string& field,sector which) const {
    const R m=get(field).mass;
    const auto f=self_energy(field,m*m,which);
    const T shift=(m/2)*(f.left.value+f.right.value)+f.scalar.value;
    // At m=0 the residue depends only on the kinetic coefficient itself.
    const T slope=m ? (m*m)*(f.left.slope+f.right.slope)+(2*m)*f.scalar.slope : T{};
    return {(-1)*real_part(shift),real_part(f.left.value+slope),real_part(f.right.value+slope)};
}

fermion_self_energy fermion_loop::renormalized(const std::string& field,R s,sector which) const {
    const R m=get(field).mass;
    auto out=self_energy(field,s,which);
    const auto ct=on_shell(field,which);
    out.left.value=out.left.value+(-1)*ct.left;
    out.right.value=out.right.value+(-1)*ct.right;
    out.scalar.value=out.scalar.value+ct.mass+(m/2)*(ct.left+ct.right);
    return out;
}
} // namespace hepcat::sm_loop
