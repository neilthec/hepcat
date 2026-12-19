#include "sm_vacuum.hpp"
#include "higgs_top.hpp"
#include "higgs_triangle.hpp"
#include "higgs_zgamma_fermion.hpp"
#include "qed_nlo_matrix_internal.hpp"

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
} // namespace hepcat::sm_loop
