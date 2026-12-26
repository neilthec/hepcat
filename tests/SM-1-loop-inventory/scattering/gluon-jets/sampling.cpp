// Run against an unmodified user SPINAS export. This checks only the
// additional proposal and its density, not a numerical cross section.
#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include "model.hpp"
#include "sm_ew.hpp"

#define HC_GLUON_QUARK
#define HC_FINAL_GLUON
constexpr double hc_cut=.8,hc_pt=10,hc_radius=.4,hc_ds=.001,hc_dc=.000001;
bool hc_is_g[4],hc_is_q[4],hc_is_tag_photon[4];
unsigned hc_order[4];
std::string hc_field,hc_key;
#include "sm_loop_hosts/particle/gluon_final.hpp"

using namespace hepcat::sm_loop::massive_ir;

static void require(bool condition,const char* why) {
    if (!condition) throw std::runtime_error(why);
}

static void check(unsigned incoming,unsigned outgoing,R mass,R daughter) {
    channel c{500,91,10,{},{},.0078,.1};
    final_jets::cuts cuts{.8,10,.4,.001,1.e-6,{},{},{}};
    c.masses[1-incoming]=125;
    c.masses[incoming]=mass;
    c.masses[outgoing]=daughter;
    cuts.quark[incoming]=cuts.quark[outgoing]=true;
    cuts.gluon[5-outgoing]=true;
    born_point b(c,.27);
    const R end=1-std::max(cuts.collinear,square(daughter/c.roots));
    const final_jets::transfer_map m(b,cuts,end);
    require(m.share>0 && m.share<1,"Expected a mixture with broad support");
    unsigned accepted=0;
    for (R u:{.05L,.3L,.65L,.95L}) for (R v:{.02L,.36L,.70L,.96L}) {
        R y=m.regulator*std::expm1(m.slope*u),x=m.energy_fraction(y,v);
        require(x>cuts.soft && x<end,"Energy mapping outside physical interval");
        const R p=momentum(c.roots*std::sqrt(1-x),0,daughter);
        const auto a=m.limits(x,y,p);
        const R eps=1.e-6L;
        const R dx=(m.energy_fraction(y,v+eps)-m.energy_fraction(y,v-eps))/(2*eps);
        const R dy=m.regulator*m.slope*std::exp(m.slope*u);
        for (R w:{.1L,.6L,.9L}) for (R phi:{.3L,2.6L,4.8L}) {
            R z;
            direction dir{};
            const bool valid=m.orient(x,y,p,w,phi,z,dir);
            require(valid==(a.lo<a.hi),"Empty interval must give zero weight");
            if (!valid) continue;
            R lab[5][4];
            born_point(c,z).recoil(x*c.roots/2,dir,lab);
            require(std::abs(dot(dir,dir)-1)<1.e-13L,"Bad gluon direction");
            const R T=final_jets::invariant(lab[m.boson],lab[outgoing])
                -square(c.masses[m.boson])-square(daughter);
            const R lo=a.lo+square(mass),hi=a.hi+square(mass);
            const R inverse=(1/lo-1/(T+square(mass)))/(1/lo-1/hi);
            require(std::abs(inverse-w)<2.e-8L,"Wrong transfer after boost or rotation");
            // Independent product of the three inverse-CDF derivatives.
            const R dT=square(T+square(mass))*(1/lo-1/hi);
            const R density=m.density(x,p,dir,lab);
            require(std::abs(dx*dy*dT/(2*a.span)*density-1)<2.e-7L,
                    "Wrong sampling Jacobian");
            ++accepted;
        }
    }
    require(accepted>20,"No useful transfer samples");
    c.masses[1-incoming]=0;
    born_point massless(c,.27);
    require(!final_jets::transfer_map(massless,cuts,end).share,"Massless beam switched sampling");
    c.masses[1-incoming]=mass+daughter;
    born_point closed(c,.27);
    require(!final_jets::transfer_map(closed,cuts,end).share,"Closed decay switched sampling");
}

int main() try {
    for (unsigned i=0;i<2;++i) for (unsigned j=2;j<4;++j) {
        check(i,j,1.3,1.3);
        check(i,j,.00216,.0047);
        check(i,j,4.2,.095);
    }
    std::cout<<"Transfer and density checks passed for both beam and daughter orders.\n";
} catch (const std::exception& e) {
    std::cerr<<e.what()<<'\n';
    return 1;
}
