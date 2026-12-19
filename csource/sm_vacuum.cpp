#include "sm_vacuum.hpp"
#include "sm_weak_sewing.hpp"
#include "sm_current.hpp"
#include "higgs_top.hpp"
#include "higgs_triangle.hpp"
#include "higgs_zgamma_fermion.hpp"
#include "qed_nlo_matrix_internal.hpp"
#include "validation_numeric.hpp"

#include <cmath>
#include <stdexcept>

namespace hepcat::sm_loop {
namespace {
namespace q = qed_loop;
using q::real;
using q::value;

// Null dyad h satisfies h.h=0, h.p=1 for the unit timelike chart p.
// It kills all metric terms, including the mass-mass and angular terms.
// The two remaining momentum links carry -x p and (1-x)p. Their sign
// cancels the closed-fermion sign. Scalar dependence enters below.
real transverse_trace() {
    const q::momentum h{1,0,0,1}, p{1,0,0,0};
    value vector{}, axial{};
    for (int i:{0,1}) for (int j:{0,1}) {
        q::wave_pair u{};
        u[i][j] = 1;
        for (int n=0; n<2; ++n) u=q::link(p,0,q::insert(h,u),false);
        vector += u[i][j];
        // Reversing the initial end changes the neutral axial weight.
        axial += i ? -u[i][j] : u[i][j];
    }
    if (axial!=value{} || vector.imag()!=0)
        throw std::runtime_error("Non-vector term in the transverse fermion trace");
    return vector.real();
}

// Integrate -x(1-x) log[1-s x(1-x)-i0], s=p^2/m^2.
// With v=|1-2x| the threshold sits at v=0. A fifth power resolves
// the endpoint logarithms and the two sides of any interior branch.
value log_moment(real s, unsigned order) {
    const real root=s>4 ? std::sqrt((s-4)/s) : 0;
    const real right=s>4 ? (4/s)/(1+root) : 1;
    value result{};
    detail::quadrature(order,[&](real t, real w) {
        const real t4=t*t*t*t, step=t*t4, weight=5*t4*w;
        if (s<=0) {
            const real p=step*(2-step)/4;
            result -= weight*p*std::log1p(-s*p);
        } else if (s<4) {
            const real p=(1-step)*(1+step)/4;
            const real log_d=s<3 ? std::log1p(-s*p) : std::log(((4-s)+s*step*step)/4);
            result -= weight*p*log_d;
        } else {
            for (bool cut:{false,true}) {
                if (cut && root==0) continue;
                const real width=cut ? root : right;
                const real d=width*step, v=cut ? root-d : root+d;
                const real p=(1+v)*(cut ? right+d : right*(1-step))/4;
                const real log_d=std::log((s/4)*d*(v+root));
                result += weight*width*p*value(-log_d,cut ? q::pi : 0);
            }
        }
    });
    return result;
}
} // namespace

vacuum_result fermion_vacuum(const model& sm, const std::string& name,
                             real mass, real p2, vacuum_parameters in, unsigned order) {
    if (!(mass>0 && in.scale>0 && in.alpha>=0 && in.alpha_s>=0 &&
          std::isfinite(mass) && std::isfinite(in.scale) && std::isfinite(p2) &&
          std::isfinite(in.alpha) && std::isfinite(in.alpha_s)))
        throw std::invalid_argument("Expected positive mass and scale, finite p^2 and nonnegative couplings");
    const auto f=neutral_current(sm,name,in.mz,in.mw);
    // Use the same mass square as the threshold. Dividing by m twice
    // can move an exactly supplied 4*m^2 to either side of the cut.
    const real m2=mass*mass;
    const real s=m2>0 && std::isfinite(m2) ? p2/m2 : p2/mass/mass;
    if (!std::isfinite(s)) throw std::invalid_argument("Invalid p^2/m^2 in vacuum polarization");
    const auto moment=log_moment(s,order);
    const real trace=transverse_trace();
    const real scale_log=2*(std::log(in.scale)-std::log(mass));
    auto coefficient = [&](real alpha_weight) {
        const real unit=alpha_weight*trace/(4*q::pi);
        vacuum_component part;
        part.pole=unit/6;
        part.zero_subtracted=unit*moment;
        part.finite=part.zero_subtracted+part.pole*scale_log;
        part.spectral=part.zero_subtracted.imag()/q::pi;
        if (!std::isfinite(part.pole) || !q::finite(part.finite) || !q::finite(part.zero_subtracted))
            throw std::overflow_error("Nonfinite fermion vacuum polarization");
        return part;
    };
    vacuum_result out;
    out.photon=coefficient(in.alpha*f.colors*f.charge*f.charge);
    out.photon_z=coefficient(in.alpha*f.colors*f.charge*f.vector_charge);
    if (f.colors==3) {
        const real g=minimal_vector_charge(sm,name,true);
        out.gluon=coefficient(in.alpha_s*g*g/2); // Tr(T^a T^b)=delta^{ab}/2
    }
    return out;
}

namespace {
void require_weak(bool condition, const char* message) {
    if (!condition) throw std::invalid_argument(message);
}

const model_particle& weak_fermion(const model& sm, const std::string& name, real m,
                                   const vacuum_parameters& in) {
    require_weak(!sm.is_feynman() && !sm.has_sewing_flags(), "Use the elementary SM");
    require_weak(std::isfinite(in.mz) && in.mz>in.mw && in.mw>0 &&
                 std::isfinite(in.scale) && in.scale>0 &&
                 std::isfinite(in.alpha) && in.alpha>=0, "Invalid weak inputs");
    const auto& f=sm.particle(name);
    require_weak(f.name==name && f.spin2==1 && (f.color==1 || f.color==3) &&
                 std::isfinite(m) && (f.mass=="0" ? m==0 && f.auxiliary=="L" : m>0),
                 "Supply the ordered fermion name and a mass consistent with the model");
    return f;
}

} // namespace
namespace sewing_detail {
// The neutrino and W rows use a single chiral product. Check both
// orientations, including reversed bracket order in the W- row.
real left_vertex(const model& sm, const model_particle& first, const model_particle& second,
                 const std::string& boson, const vacuum_parameters& in) {
    const auto& a=sm.algebra();
    const bool reverse=boson=="W-";
    const auto legs=std::vector<std::string>{first.name,second.antiname,boson};
    const model_vertex* row=nullptr;
    for (const auto& v:sm.vertices()) if (v.legs==legs) {
        require_weak(!row && !v.pending_constructive_derivation,"Invalid weak coupling");
        row=&v;
    }
    require_weak(row,"Missing weak current for these flavors");
    const auto& n=a.node(row->expression);
    require_weak(n.head=="Times" && n.args.size()==2,"Expected a single left-handed product");
    unsigned seen=0;
    for (Id id:n.args) {
        const auto& b=a.node(id);
        require_weak(b.head=="SpinorChain" && b.args.size()==2,"Expected a bracket");
        unsigned bit=0;
        for (int j:{0,1}) {
            const auto& spin=a.node(b.args[j]);
            require_weak(spin.head=="Spinor" && spin.args.size()==3,"Expected spinors");
            const auto& kind=a.node(spin.args[1]).head;
            const bool square=kind=="\"Square\"";
            const int slot=(j^reverse) ? (square ? 3 : 1) : (square ? 2 : 3);
            const auto& type=a.node(spin.args[0]).head;
            const auto& particle=slot==1 ? first : second;
            const bool massless=slot!=3 && particle.mass=="0";
            require_weak((square || kind=="\"Angle\"") && a.leg(spin.args[2])==slot &&
                         type==(massless ? "\"Helicity\"" : "\"Spin\"") &&
                         (j==0 || bit==(1u<<square)), "Unsupported chiral spinor product");
            bit=1u<<square;
        }
        seen|=bit;
    }
    require_weak(seen==3,"Expected one bracket of each chirality");
    const real c=in.mw/in.mz, sw=std::sqrt((1-c)*(1+c));
    const auto pars=validation::model_parameters(sm,{{"MW",in.mw},{"SW",sw}});
    value e{};
    for (const auto& item:sm.variables()) if (item.name=="EE")
        e=validation::evaluate_scalar(a,item.symbol,pars);
    const value g=validation::evaluate_scalar(a,row->factor,pars);
    require_weak(q::finite(g) && g.imag()==0 && q::finite(e) && e.imag()==0 && e.real()>0,
                 "Invalid elementary weak coupling");
    return -g.real()*(boson=="Z" ? in.mz : in.mw)/(std::sqrt(2.L)*e.real());
}

// Project the coefficient of (a,p)(b,p) with two null dyads. For the
// mass-mass term use two unit temporal dyads. Each insertion switches
// the end carrying the weak coupling. Both momentum links switch it
// back, while a mass link retains the switch.
real weak_trace(real left, real right, bool mass_links) {
    const q::momentum p{1,0,0,0}, h{1,0,0,1};
    const q::momentum zero{};
    value sum{};
    for (int i:{0,1}) for (int j:{0,1}) {
        q::wave_pair u{};
        u[i][j]=1;
        for (int k=0; k<2; ++k) {
            for (int n:{0,1}) {
                u[0][n]*=left;
                u[1][n]*=right;
            }
            u=mass_links ? q::link(zero,1,q::insert(p,u),false)
                         : q::link(p,0,q::insert(h,u),false);
        }
        sum+=u[i][j];
    }
    return sum.real();
}

} // namespace sewing_detail
using sewing_detail::weak_trace;
using sewing_detail::left_vertex;
namespace {
weak_vacuum_result weak_pair(real m, real n, real s, int colors,
                             real left, real right, vacuum_parameters in, unsigned order) {
    const real a=m*m, b=n*n, threshold=(m+n)*(m+n), low=(m-n)*(m-n);
    require_weak(std::isfinite(s) && std::isfinite(threshold) && order>=2 && order<=1024,
                 "Invalid invariant, mass or quadrature order");
    const real unit=in.alpha*colors/(4*q::pi);
    const real pp=unit*weak_trace(left,right,false); // 8 A in units of e^2 Nc/(16 pi^2)
    const real mm=unit*weak_trace(left,right,true);  // 4 B in the same units
    weak_vacuum_result out;
    auto& T=out.transverse;
    auto& L=out.longitudinal;
    L.pole=pp*(a+b)/4-mm*m*n;
    T.pole=s*pp/6-L.pole;
    const real log_scale=2*std::log(in.scale);
    if (threshold==0) {
        // A massless chiral pair. The dimensionless C diverges at zero
        // but the self-energy s*C has a continuous zero there.
        if (s!=0) {
            T.finite=T.pole*value(log_scale-std::log(std::abs(s))+5.L/3,s>0 ? q::pi : 0);
            T.zero_subtracted=T.finite;
        }
    } else {
        // The angular trace is reduced at D=4-2 epsilon before taking
        // the limit. Its metric term gives -Delta. Combining with the
        // shifted momentum and mass links leaves L=(4 A M^2 - 4 B m n).
        const bool open=s>threshold;
        const real gap=open ? std::sqrt((s-threshold)/s)*std::sqrt((s-low)/s) : 0;
        const real start=open ? 2*a/(s+a-b+s*gap) : m/(m+n);
        const real end=open ? 2*b/(s+b-a+s*gap) : n/(m+n);
        detail::quadrature(order,[&](real t, real w) {
            // Split at the two roots above threshold or at the coincident
            // root of the threshold polynomial below it. Resolve endpoint
            // logs using t^5 from both sides of every segment.
            auto sample = [&](real x0,real y0,real width,int segment) {
                if (!width) return;
                for (bool reverse:{false,true}) {
                    const real u=t*t*t*t*t/2, v=1-u;
                    const real weight=w*2.5L*t*t*t*t*width;
                    const real dx=width*(reverse ? v : u), dy=width*(reverse ? u : v);
                    const real x=x0+dx, y=y0+dy, xy=x*y, M=y*a+x*b;
                    real d;
                    if (open) {
                        if (segment<0) d=s*dy*(dy+gap);
                        else if (segment>0) d=s*dx*(dx+gap);
                        else d=-s*dx*dy;
                    } else {
                        const real r=(m+n)*(segment<0 ? dy : dx);
                        d=r*r+(threshold-s)*xy;
                    }
                    const real ratio=s*xy/M;
                    const value change=std::abs(ratio)<.5L ? value(-std::log1p(-ratio),0)
                        : value(std::log(M)-std::log(std::abs(d)),d<0 ? q::pi : 0);
                    const value full=log_scale-std::log(M)+change;
                    const real l=weight*(pp*M/2-mm*m*n);
                    L.finite+=l*full;
                    L.zero_subtracted+=l*change;
                    const value p=weight*pp*xy*s*full;
                    T.finite+=p-l*full;
                    T.zero_subtracted+=p-l*change;
                }
            };
            sample(0,end+gap,start,-1);
            if (open) sample(start,end,gap,0);
            sample(start+gap,0,end,1);
        });
    }
    for (auto part:{&T,&L}) {
        part->spectral=part->finite.imag()/q::pi;
        if (!q::finite(part->finite) || !q::finite(part->zero_subtracted) || !std::isfinite(part->pole))
            throw std::overflow_error("Nonfinite weak vacuum polarization");
    }
    return out;
}
} // namespace

weak_vacuum_result fermion_zz(const model& sm, const std::string& name,
                              real mass, real p2, vacuum_parameters input, unsigned order) {
    const auto& f=weak_fermion(sm,name,mass,input);
    real left=0, right=0;
    if (mass==0) left=left_vertex(sm,f,f,"Z",input);
    else {
        const auto v=neutral_current(sm,name,input.mz,input.mw);
        left=v.vector_charge+v.axial_charge;
        right=v.vector_charge-v.axial_charge;
    }
    return weak_pair(mass,mass,p2,f.color,left,right,input,order);
}

weak_vacuum_result fermion_ww(const model& sm, const std::string& down, const std::string& up,
                              real md, real mu, real p2, vacuum_parameters input, unsigned order) {
    const auto& d=weak_fermion(sm,down,md,input);
    const auto& u=weak_fermion(sm,up,mu,input);
    const real left=left_vertex(sm,d,u,"W+",input);
    const real conjugate=left_vertex(sm,u,d,"W-",input);
    require_weak(d.color==u.color && std::abs(left-conjugate)<=128*q::eps*std::abs(left),
                 "Inconsistent color or conjugate W couplings");
    return weak_pair(md,mu,p2,d.color,left,0,input,order);
}
inclusive_current quark_current(const model& sm,const std::string& down,
                                const std::string& up,vacuum_parameters in) {
    const bool charged=down!=up;
    const real mass=charged ? in.mw : in.mz;
    const auto& d=sm.particle(down);
    const auto& u=sm.particle(up);
    require_weak(!sm.is_feynman() && !sm.has_sewing_flags() &&
                 d.color==3 && u.color==3 && d.spin2==1 && u.spin2==1 &&
                 d.name==down && u.name==up && in.mz>in.mw && in.mw>0 &&
                 in.alpha>0 && std::isfinite(in.alpha) && in.scale>0 &&
                 std::isfinite(in.scale) && std::isfinite(in.mz) &&
                 in.alpha_s>=0 && std::isfinite(in.alpha_s),"Invalid massless quark inputs");
    real left=0,right=0;
    if (charged) {
        left=left_vertex(sm,d,u,"W+",in);
        const real partner=left_vertex(sm,u,d,"W-",in);
        require_weak(std::abs(left-partner)<=128*q::eps*std::abs(left),
                     "Charged couplings disagree");
    } else {
        const auto v=neutral_current(sm,down,in.mz,in.mw);
        left=v.vector_charge+v.axial_charge;
        right=v.vector_charge-v.axial_charge;
    }
    const real g=minimal_vector_charge(sm,down,true);
    require_weak(std::abs(g-minimal_vector_charge(sm,up,true))<128*q::eps,
                 "Inconsistent quark-gluon coupling");
    inclusive_current out{};
    // Cut the transverse massless two-point function. weak_trace is
    // 4 (gL^2+gR^2). Contracting the transverse projector gives
    // 2 s (gL^2+gR^2) before the three-state spin average.
    out.born=mass*mass*(4*q::pi*in.alpha)*d.color*weak_trace(left,right,false)/6;

    const real l=2*std::log(in.scale/mass),pi2=q::pi*q::pi;
    out.interference=massless_vertex(l);
    // Both final-state dipoles. The ratio Gamma(1-e)^3/Gamma(1-3e)
    // multiplies [2/e^2+(3+e)/(e(1-3e))] before scale expansion.
    out.integrated_dipoles={2,3+2*l, 10-pi2+3*l+l*l};
    // Analytic integrals of each finite term over x2 in [1-x1,1].
    // By symmetry the two results coincide, each equals -int x1/2 dx1.
    out.real_remainder=-.5L;
    const real cf=(d.color*d.color-1)/(2.L*d.color);
    const real correction=out.interference.finite+out.integrated_dipoles.finite+
                          out.real_remainder;
    out.squared=out.born*(1+g*g*cf*in.alpha_s*correction/(2*q::pi));
    out.width=out.squared/(16*q::pi*mass);
    if (!(out.width>0 && std::isfinite(out.width)))
        throw std::overflow_error("Invalid inclusive width");
    return out;
}
} // namespace hepcat::sm_loop
