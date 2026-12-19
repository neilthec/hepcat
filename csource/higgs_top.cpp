#include "higgs_top.hpp"
#include "higgs_triangle.hpp"
#include "qed_nlo_matrix_internal.hpp"
#include "sewing_model.hpp"
#include "validation_numeric.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>

namespace hepcat::sm_loop {
namespace {
namespace q = qed_loop;
using q::momentum;
using q::real;
using q::value;

void check(bool ok, const char* message) {
    if (!ok) throw std::invalid_argument(message);
}

bool bracket(const Algebra& a, Id id, bool square) {
    const auto& n = a.node(id);
    if (n.head!="SpinorChain" || n.args.size()!=2) return false;
    for (int j : {0,1}) {
        const auto& spinor = a.node(n.args[j]);
        if (spinor.head!="Spinor" || spinor.args.size()!=3 ||
            a.node(spinor.args[0]).head!="\"Spin\"" ||
            a.node(spinor.args[1]).head!=(square ? "\"Square\"" : "\"Angle\"") ||
            a.leg(spinor.args[2])!=j+1) return false;
    }
    return true;
}

// A.+ and A.- must be the two minimal emissions of the same charge.
// The scalar must couple with equal coefficients to <12> and [12].
// After crossing the scalar acts as the identity on the open spinor ends.
real read_couplings(const model& sm, const std::string& name, real mh, real mf,
                    bool gluons, fermion_result& out, bool scalar_vertex=true) {
    const auto& f = sm.particle(name);
    check(f.spin2==1 && f.mass!="0" && (f.color==3 || (f.color==1 && !gluons))
          && f.name==name, "Expected a massive fermion in a supported representation");
    const auto& a = sm.algebra();
    const auto pars = scalar_vertex ?
        validation::model_parameters(sm, {{f.mass,mf},{sm.particle("h").mass,mh}}) :
        validation::model_parameters(sm, {});
    auto scalar = [&](Id id) {
        const auto z = validation::evaluate_scalar(a,id,pars);
        check(std::isfinite(z.real()) && z.imag()==0, "Expected real SM couplings");
        return z.real();
    };
    auto parameter = [&](const std::string& name) {
        for (const auto& v: sm.variables()) if (v.name==name) return scalar(v.symbol);
        throw std::invalid_argument("Missing SM input "+name);
    };
    const real e = parameter("EE");
    check(e>0,"Expected positive electromagnetic coupling");
    const real g = gluons ? parameter("GG") : e;
    check(g>0, "Expected a positive gauge coupling");
    const real vev = 2*parameter("MW")*parameter("SW")/e;
    check(vev>0,"Expected positive electroweak scale");

    auto cubic = [&](const std::string& boson) -> const model_vertex& {
        const std::vector<std::string> legs{f.name,f.antiname,boson};
        const model_vertex* found = nullptr;
        for (const auto& v : sm.vertices()) if (v.legs==legs) {
            check(!found && !v.pending_constructive_derivation, "Fermion cubic is ambiguous or pending");
            found = &v;
        }
        check(found, "Missing elementary fermion coupling");
        return *found;
    };
    for (bool minus : {false,true}) {
        const auto& v = cubic(gluons ? (minus ? "G.-" : "G.+") : (minus ? "A.-" : "A.+"));
        const auto& n = a.node(v.expression);
        check(n.head=="Times" && n.args.size()==2, "Expected minimal vector coupling");
        const int k = bracket(a,n.args[0],minus) ? 1 : 0;
        const auto& x = a.node(n.args[k]);
        check(bracket(a,n.args[1-k],minus) &&
              x.head.substr(x.head.find_last_of(char(96))+1)==(minus ? "xTildeFactor" : "xFactor") &&
              x.args.size()==2 && a.leg(x.args[0])==1 && a.leg(x.args[1])==2,
              "Unsupported fermion vector insertion");
        const real charge = scalar(v.factor)/(std::sqrt(2.L)*g);
        if (!minus) out.charge = charge;
        else check(std::abs(charge-out.charge)<=128*q::eps*std::abs(charge),
                   "Inconsistent helicity couplings");
    }
    if (!scalar_vertex) return out.charge;
    const auto& h = cubic("h");
    const auto& n = a.node(h.expression);
    check(n.head=="Plus" && n.args.size()==2, "Expected scalar Yukawa coupling");
    const int k = bracket(a,n.args[0],false) ? 0 : 1;
    check(bracket(a,n.args[k],false) && bracket(a,n.args[1-k],true),
          "Unsupported scalar spinor structure");
    out.yukawa = -scalar(h.factor);
    out.colors = f.color;
    const real color_trace = gluons ? .5L : real(out.colors);
    out.yukawa_over_sm = out.yukawa*vev/mf;
    return color_trace*out.charge*out.charge*out.yukawa_over_sm;
}

// The scalar marks the beginning of a cycle. Only the two photon
// insertions flip ends, so this three-link trace survives reversal.
value trace(const momentum& p, const momentum& l, const momentum& r,
            const momentum& a, const momentum& b) {
    value sum{};
    for (int i : {0,1}) for (int j : {0,1}) {
        q::wave_pair u{};
        u[i][j] = 1;
        u = q::link(r,1,u,false);
        u = q::link(l,1,q::insert(b,u),false);
        u = q::link(p,1,q::insert(a,u),false);
        sum += u[i][j];
    }
    return sum;
}

// One traversal. k1,k2 are scaled by m_h, so 2 k1.k2 = 1. The three
// masses in trace() are scaled by m_f. A term with two external momenta
// carries s=m_h^2/m_f^2, and terms with odd numbers of momenta vanish.
value traversal(const momentum& k1, const momentum& a,
                const momentum& k2, const momentum& b,
                const triangle_moments& moments, real& uv) {
    const value mass = trace({},{},{},a,b);
    // Q(l) is the quadratic loop-momentum part before shifting. Spinor
    // completeness gives Q=4[4(a.l)(b.l)-(a.b)l^2]. Thus each direction
    // orthogonal to the external space contributes -mass to the metric
    // contraction. Compute the 4D part independently, so a pole is visible.
    value q4{};
    for (int j=0; j<4; ++j) {
        const auto l = q::axis(j);
        q4 += real(q::metric(j))*(trace(l,l,l,a,b)-mass);
    }
    uv = std::max(uv, std::abs(q4)/2);
    if (std::abs(q4)>1024*q::eps) throw std::runtime_error("Uncancelled fermion triangle pole");

    // In D=4-2 epsilon, 2 int Q/(l^2-Delta)^3 is
    // [q4 - (D-4)*mass] Gamma(epsilon) Delta^(-epsilon)/2.
    // The finite remnant +mass cancels the constant part of mass/Delta.
    // Form the difference analytically before dividing by s. The closed
    // fermion sign leaves the polynomial below over Delta=1-s*x*y-i0.
    auto numerator = [&](real x, real y) {
        auto l = q::scaled(k1,-x);
        q::add(l,k2,y);
        auto p = l;
        q::add(p,k1);
        return trace(p,l,q::difference(l,k2),a,b)-mass + mass*(x*y);
    };
    // Exact quadratic interpolation. Only the loop-independent numerator
    // is evaluated here, so no propagator is sampled on its pole.
    const value c = numerator(0,0), x = numerator(1,0), y = numerator(0,1);
    const value xm = numerator(-1,0), ym = numerator(0,-1);
    const value linear = (x-xm+y-ym)/2.L;
    const value square = (x+xm+y+ym)/2.L-2.L*c;
    const value mixed = numerator(1,1)-x-y+c;
    return c*moments.one + linear*moments.x + square*moments.xx + mixed*moments.xy;
}
} // namespace

real minimal_vector_charge(const model& sm, const std::string& name, bool gluons) {
    check(!sm.is_feynman() && !sm.has_sewing_flags(), "Use the elementary constructive model");
    fermion_result out;
    return read_couplings(sm,name,0,0,gluons,out,false);
}

fermion_result higgs_fermion_couplings(const model& sm, const std::string& name,
                                       real mh, real mf) {
    check(!sm.is_feynman() && !sm.has_sewing_flags(), "Use the elementary constructive model");
    check(std::isfinite(mh) && mh>0 && std::isfinite(mf) && mf>0, "Expected positive finite masses");
    fermion_result out;
    const auto sewing = make_sewing_model(sm);
    read_couplings(sewing.blocks.vertices,name,mh,mf,false,out);
    return out;
}

fermion_result higgs_fermion(const model& sm, const std::string& name, real mh,
                             real mf, unsigned order, bool gluons) {
    check(!sm.is_feynman() && !sm.has_sewing_flags(), "Use the elementary constructive model");
    check(std::isfinite(mh) && mh>0 && std::isfinite(mf) && mf>0, "Expected positive finite masses");
    fermion_result out;
    const auto sewing = make_sewing_model(sm);
    const real weight = read_couplings(sewing.blocks.vertices,name,mh,mf,gluons,out);
    const auto moments = integrate_triangle((mh/mf)*(mh/mf),order);
    const momentum k1{.5L,0,0,.5L}, k2{.5L,0,0,-.5L};
    const real h = 1/std::sqrt(2.L);
    const momentum a{0,h,q::I*h,0}, b{0,-h,q::I*h,0};
    const momentum am{0,h,-q::I*h,0}, bm{0,-h,-q::I*h,0};
    auto sew = [&](const momentum& u, const momentum& v) {
        const auto first = traversal(k1,u,k2,v,moments,out.uv_pole);
        return first + traversal(k2,v,k1,u,moments,out.uv_pole);
    };
    out.form_factor = sew(a,b);
    out.minus_minus = sew(am,bm);
    out.opposite = sew(a,bm);
    out.weighted = weight*out.form_factor;
    // Shift the other polarization by its own momentum. This avoids a
    // trivial zero from the orthogonality of transverse and axial vectors.
    auto ar = a, br = b;
    q::add(ar,k1);
    q::add(br,k2);
    out.ward1 = sew(k1,br);
    out.ward2 = sew(ar,k2);
    return out;
}

fermion_result higgs_top(const model& sm, real mh, real mt, unsigned order) {
    return higgs_fermion(sm,"t",mh,mt,order);
}
} // namespace hepcat::sm_loop
