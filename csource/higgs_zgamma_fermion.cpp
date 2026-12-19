#include "higgs_zgamma_fermion.hpp"
#include "higgs_zgamma_moments.hpp"
#include "higgs_triangle.hpp"
#include "higgs_top.hpp"
#include "model.hpp"
#include "qed_nlo_matrix_internal.hpp"
#include "validation_numeric.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>
#include <vector>

namespace hepcat::sm_loop {
namespace {
namespace q = qed_loop;
using q::momentum;
using q::real;
using q::value;

void check(bool ok, const char* what) {
    if (!ok) throw std::invalid_argument(what);
}

// Set x=(1-y)u, p=y(1-y), rho=z+(s-z)u, h=sqrt(|4-rho|).
// Integrate 1 and p over 1-rho*p-i0 with respect to y. The substitution
// v=|1-2y| reduces this to a quadratic denominator. Above threshold keep
// both the principal value and the imaginary part of the interior pole.
std::pair<value,value> slice(real rho, real h, bool above) {
    if (rho<.25L) {
        // Integral of p^n is (n!)^2/(2n+1)!. Avoid subtracting nearly
        // equal terms in (one-1)/rho at small rho.
        real moment = 0;
        real term = 1.L/6;
        for (unsigned n=1; term>=q::eps*moment; ++n) {
            moment += term;
            term *= rho*(n+1)/(2*(2*n+3));
        }
        return {1+rho*moment,moment};
    }
    const real r = std::sqrt(rho);
    const value one = above ? value(-4*std::asinh(h/2),2*q::pi)/(r*h)
                            : value(4*std::atan2(r,h)/(r*h),0);
    return {one, (one-1.L)/rho};
}
} // namespace

zgamma_moments integrate_zgamma(real s, real z, unsigned order) {
    check(std::isfinite(s) && std::isfinite(z) && s>z && z>=0,
          "Z photon triangle requires finite s > z >= 0");
    zgamma_moments m;
    // Integrating in h cancels the 1/h singularity at threshold. Compute
    // each width by rationalizing the difference of the two roots. Even
    // when the photon is soft, u remains resolved throughout the triangle.
    auto interval = [&](real lo, real hi, bool above) {
        if (lo>=hi) return;
        const real first=std::sqrt(std::abs(lo-4)), last=std::sqrt(std::abs(hi-4));
        const real span=(hi-lo)/(first+last), fraction=(hi-lo)/(s-z);
        const real offset=(lo-z)/(s-z);
        detail::quadrature(order,[&](real t, real w) {
            auto add_interval = [&](real start, real end) {
                const real v = start+(end-start)*t;
                const real h = (1-v)*first+v*last;
                const real u = offset + fraction*v*(first+h)/(first+last);
                const auto [a,b] = slice(z+(s-z)*u,h,above);
                // Fold y and 1-y together, retaining the Jacobian 1-y.
                const real weight = w*(end-start)*fraction*h/(first+last);
                m.one += weight*a;
                m.x   += weight*u*(a-2.L*b);
                m.xx  += weight*u*u*(a-3.L*b);
                m.yy  += weight*b;
                m.xy  += weight*u*b;
            };
            // Resolve the light-fermion logarithm over large mass ratios.
            real start=0;
            if (above) for (real edge=8*std::max(first,1.L); edge<last; edge*=8) {
                const real end=(edge-first)/span;
                add_interval(start,end);
                start=end;
            }
            add_interval(start,1);
        });
    };
    interval(z,std::min(s,4.L),false);
    interval(std::max(z,4.L),s,true);
    m.y = 2.L*m.yy;
    m.yz = m.yy-m.xy;
    check(q::finite(m.one) && q::finite(m.xx) && q::finite(m.xy),
          "Could not resolve the thresholds of the Z photon triangle");
    return m;
}

namespace {
// The two independent products in the Z row are <31>[23] and [31]<23>.
// Determine the chirality from the spinors rather than a parameter name.
void read_z_couplings(const model& sm, const std::string& name, real mz,
                      real mw, zgamma_fermion_result& out) {
    const auto& a = sm.algebra();
    const real sw = std::sqrt((1-mw/mz)*(1+mw/mz));
    const auto pars = validation::model_parameters(sm, {{"MW",mw},{"SW",sw}});
    auto scalar = [&](Id id) {
        const auto z = validation::evaluate_scalar(a,id,pars);
        check(std::isfinite(z.real()) && z.imag()==0, "Expected a real neutral-current coupling");
        return z.real();
    };
    real e = 0;
    for (const auto& item : sm.variables()) if (item.name=="EE") e = scalar(item.symbol);
    check(e>0, "Missing or invalid electromagnetic coupling");
    const std::vector<std::string> legs{name,sm.antiparticle(name),"Z"};
    const model_vertex* vertex = nullptr;
    for (const auto& v:sm.vertices()) if (v.legs==legs) {
        check(!vertex && !v.pending_constructive_derivation, "Ambiguous or pending Z amplitude");
        vertex = &v;
    }
    check(vertex, "Missing Z amplitude");
    const auto& n = a.node(vertex->expression);
    check(n.head=="Plus" && n.args.size()==2,"Expected two chiral products");
    std::array<real,2> g{};
    std::array<bool,2> seen{};
    for (Id term:n.args) {
        const auto& t = a.node(term);
        check(t.head=="Times","Malformed neutral current");
        int chirality = -1;
        unsigned mask = 0;
        real coeff = -scalar(vertex->factor)*mz/(std::sqrt(2.L)*e);
        for (Id id:t.args) {
            const auto& b = a.node(id);
            if (b.head!="SpinorChain") {
                coeff *= scalar(id);
                continue;
            }
            check(b.args.size()==2, "Expected a simple spinor bracket");
            int slot[2]{}, type[2]{};
            for (int j=0; j<2; ++j) {
                const auto& spin = a.node(b.args[j]);
                check(spin.head=="Spinor" && spin.args.size()==3 &&
                      a.node(spin.args[0]).head=="\"Spin\"", "Invalid Z spinor");
                slot[j] = a.leg(spin.args[2]);
                const auto& kind = a.node(spin.args[1]).head;
                check(kind=="\"Angle\"" || kind=="\"Square\"", "Unknown spinor type");
                type[j] = kind=="\"Square\"";
            }
            const bool second = slot[0]==2 && slot[1]==3;
            check((second || (slot[0]==3 && slot[1]==1)) && type[0]==type[1],
                  "Unsupported Z bracket");
            const int ch = type[0]^second;
            check((chirality<0 || chirality==ch) && !(mask & (1u<<second)),
                  "Inconsistent Z product");
            chirality = ch;
            mask |= 1u<<second;
        }
        check(mask==3 && !seen[chirality],"Duplicated or incomplete neutral current");
        seen[chirality] = true;
        g[chirality] = coeff;
    }
    out.vector_charge = (g[0]+g[1])/2;
    out.axial_charge = (g[0]-g[1])/2;
}

// The reversed traversal takes (p,l,r) to (-r,-l,-p) and exchanges the
// insertions. The axial insertion weights the two incoming ends oppositely.
value cycle(momentum p, momentum l, momentum r, const momentum& a,
            const momentum& b, bool axial, bool reverse) {
    if (reverse) {
        std::swap(p,r);
        for (auto k:{&p,&l,&r}) for (auto& c:*k) c = -c;
    }
    auto insert_z = [&](q::wave_pair u) {
        if (axial) for (auto& c:u[1]) c = -c;
        return q::insert(b,u);
    };
    value sum{};
    for (int i:{0,1}) for (int j:{0,1}) {
        q::wave_pair u{};
        u[i][j] = 1;
        u = q::link(r,1,u,false);
        u = q::link(l,1,reverse ? q::insert(a,u) : insert_z(u),false);
        u = q::link(p,1,reverse ? insert_z(u) : q::insert(a,u),false);
        sum += u[i][j];
    }
    return sum;
}

value project(const momentum& a, const momentum& b, real lambda, const zgamma_moments& m,
              zgamma_fermion_result& out) {
    auto trace = [&](const momentum& p, const momentum& l, const momentum& r) {
        // Pair the two orientations before integration, including at the
        // level of the loop-momentum terms. No axial integral remains.
        const auto axial = cycle(p,l,r,a,b,true,false)+cycle(p,l,r,a,b,true,true);
        out.axial_residual = std::max(out.axial_residual,std::abs(axial));
        return cycle(p,l,r,a,b,false,false)+cycle(p,l,r,a,b,false,true);
    };
    const auto mass = trace({},{},{});
    value q4{};
    for (int j=0; j<4; ++j) {
        const auto l = q::axis(j);
        q4 += real(q::metric(j))*(trace(l,l,l)-mass);
    }
    out.uv_pole = std::max(out.uv_pole,std::abs(q4)/2);
    // As for two photons, the extra-dimensional angular average leaves
    // +mass. k and qz are in units of mh. The variable part of the shifted
    // trace has two momentum insertions and therefore scales as mh^2/mf^2.
    auto shifted = [&](real x, real y, real d) {
        const momentum k{d/2,0,0,d/2}, qz{1-d/2,0,0,-d/2};
        auto l = q::scaled(k,-x);
        q::add(l,qz,y);
        auto p = l;
        q::add(p,k);
        return trace(p,l,q::difference(l,qz))-mass + mass*y*(1-y-d*(1-x-y));
    };
    // d=1-mz^2/mh^2. The d=0 coefficient has no x dependence and is
    // quadratic in y. Check that it vanishes at y=0 and y=1/2, so it is
    // proportional to y(1-2y). Its integral is zero because m.y=2*m.yy.
    // Divide the remaining quadratic in d by d algebraically. This keeps
    // the photon energy from becoming a small numerical denominator.
    if (std::max(std::abs(shifted(0,0,0)),std::abs(shifted(0,.5L,0))) >
        4096*q::eps*std::max(1.L,std::abs(mass)))
        throw std::runtime_error("Unexpected soft photon term in the Z photon triangle");
    auto numerator = [&](real x, real y) {
        const auto plus = shifted(x,y,1), minus = shifted(x,y,-1);
        return (plus-minus)/2.L + lambda*((plus+minus)/2.L-shifted(x,y,0));
    };
    // Interpolate the quadratic polynomial, keeping x and y distinct.
    const auto c = numerator(0,0), x = numerator(1,0), y = numerator(0,1);
    const auto xm = numerator(-1,0), ym = numerator(0,-1);
    return c*m.one + (x-xm)/2.L*m.x + (y-ym)/2.L*m.y
         + ((x+xm)/2.L-c)*m.xx + ((y+ym)/2.L-c)*m.yy
         + (numerator(1,1)-x-y+c)*m.xy;
}
} // namespace

zgamma_fermion_result neutral_current(const model& sm,const std::string& name,
                                      real mz,real mw) {
    check(std::isfinite(mz) && mz>mw && mw>0,"Expected finite mz > mw > 0");
    zgamma_fermion_result out;
    out.charge=minimal_vector_charge(sm,name,false);
    out.colors=sm.particle(name).color;
    read_z_couplings(sm,name,mz,mw,out);
    return out;
}

zgamma_fermion_result higgs_zgamma_fermion(const model& sm, const std::string& name,
                                           real mh, real mz, real mw, real mf, unsigned order) {
    check(!sm.is_feynman(), "Use the elementary constructive model");
    check(std::isfinite(mh) && mh>mz && mz>mw && mw>0 && std::isfinite(mf) && mf>0,
          "Expected finite positive mh > mz > mw and a positive fermion mass");
    zgamma_fermion_result out;
    const auto f = higgs_fermion_couplings(sm,name,mh,mf);
    out.charge = f.charge;
    out.colors = f.colors;
    out.yukawa_over_sm = f.yukawa_over_sm;
    read_z_couplings(sm,name,mz,mw,out);

    const auto m = integrate_zgamma((mh/mf)*(mh/mf),(mz/mf)*(mz/mf),order);
    const real r = mz/mh, u = ((mh-mz)/mh)*(1+r)/2, h = 1/std::sqrt(2.L);
    const momentum k{u,0,0,u}, qz{1-u,0,0,-u};
    const momentum a{0,h,q::I*h,0}, b{0,-h,q::I*h,0};
    const momentum am{0,h,-q::I*h,0}, bm{0,-h,-q::I*h,0};
    const momentum longitudinal{u/r,0,0,-(1-u)/r};
    auto sew = [&](const momentum& photon, const momentum& z) {
        return project(photon,z,2*u,m,out);
    };
    out.form_factor = sew(a,b);
    out.minus_minus = sew(am,bm);
    out.opposite = sew(a,bm);
    out.longitudinal = sew(a,longitudinal);
    // A longitudinal Z probes the photon Ward identity nontrivially.
    // Also test conservation of the vector part of the neutral current.
    out.ward_photon = sew(k,longitudinal);
    auto ar = a;
    q::add(ar,k);
    out.ward_vector = sew(ar,qz);
    out.weighted = out.colors*out.charge*out.vector_charge*out.yukawa_over_sm*out.form_factor;
    if (out.axial_residual>4096*q::eps/r || out.uv_pole>4096*q::eps/r)
        throw std::runtime_error("Unresolved axial or ultraviolet part in the Z photon triangle");
    return out;
}
} // namespace hepcat::sm_loop
