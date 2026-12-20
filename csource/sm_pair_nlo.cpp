#include "sm_pair_nlo.hpp"
#include "loop_integral.hpp"
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace hepcat::sm_loop {
namespace {
using R=long double;
void common_tree(R x,R y) {
    if (!(std::abs(x-y)<=1.e-12L*std::max(std::abs(x),std::abs(y))))
        throw std::runtime_error("Inconsistent charged pair Born amplitudes");
}
}
pair_nlo_result::spin pair_nlo_result::helicity(std::array<int,4> h) const {
    const auto g=photonic.helicity(h);
    const auto w=weak.helicity(h);
    common_tree(g.born,w.born);
    spin result{w.born,{{},w.loop.ir,w.loop.finite}};
    for (const auto& x:{g.initial,g.final,g.interference}) {
        result.loop.double_pole+=x.double_pole;
        result.loop.single_pole+=x.single_pole;
        result.loop.finite+=x.finite;
    }
    return result;
}

pair_nlo_result evaluate_pair_nlo(const weak_pair& p,R s,R cosine) {
    const auto k=p.kinematics(s);
    pair_nlo_result out;
    out.photonic=evaluate_pair_virtual(k,cosine,p.scale());
    out.weak=p.evaluate(s,cosine);
    out.born=out.weak.born;
    common_tree(out.born,out.photonic.born);
    out.virt=out.photonic.virt;
    out.virt.single_pole+=out.weak.loop.ir.real();
    out.virt.finite+=out.weak.loop.finite.real();
    return out;
}

pair_nlo_rate integrate_pair_nlo(const weak_pair& p,R s,unsigned order,R min_pair_mass) {
    const auto k=p.kinematics(s);
    const auto photon=integrate_photonic_pair(k,p.scale(),order,min_pair_mass);
    pair_nlo_rate out;
    out.born=photon.born;
    out.photonic=photon.virt;
    out.real=photon.real;
    // A finite exchange can still vary rapidly near either beam. On
    // each half interval set |cos(theta)|=1-t^3. Its Jacobian resolves
    // the endpoint logarithms without evaluating a forward amplitude.
    const R ratio=std::sqrt((s-4*k.m*k.m)/(s-4*k.beam_mass*k.beam_mass));
    const R flux=ratio/(32*std::acos(-1.L)*s);
    R born=0;
    for (auto [t,w]:loop_sewing::integral::unit_rule(order)) {
        const R weight=3*t*t*w*flux;
        for (int sign:{1,-1}) {
            const auto v=p.evaluate(s,sign*(1-t*t*t));
            born+=weight*v.born;
            out.weak+=weight*v.loop.finite.real();
        }
    }
    common_tree(out.born,born);
    out.virt=out.photonic;
    out.virt.finite+=out.weak;
    out.inclusive=out.born+out.virt.finite+out.real.finite;
    if (!std::isfinite(out.inclusive)) throw std::runtime_error("Nonfinite electroweak rate");
    return out;
}
} // namespace hepcat::sm_loop
