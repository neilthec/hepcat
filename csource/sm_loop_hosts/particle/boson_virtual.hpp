#pragma once

#include "host_virtual.hpp"
#if defined(HC_BOSON_PAIR)
#include "boson_pair.hpp"
#elif defined(HC_CHARGED_BOSON)
#include "charged_boson.hpp"
#else
#error "Select a two-boson beam before including boson_virtual.hpp"
#endif

namespace hepcat::sm_loop {

// The emitted process sums final spins and colors and averages the
// incident spins. Both incoming bosons are color singlets. All charged
// legs are massive in model 1, so neither order has a collinear pole.
// Keep the EW and QCD interferences separate for the real subtraction.
inline host_virtual boson_virtual(const model& sm, long double roots, long double z) {
    host_virtual r;
#if defined(HC_BOSON_PAIR)
    // Each compiled host fixes the model, incident pair and outgoing
    // field. Reuse the prepared tensors, never the previous event.
    static boson_pair_project::process process(sm, hc_key, hc_field);
    process.set_kinematics(roots*roots, z);
    const auto ew = process.interference();
    r.born = process.amp2();
    r.ew_single = ew.ir.real();
    r.ew_finite = ew.finite.real();
    if (sm.particle(hc_field).color == 3) {
        const auto qcd = process.interference(true);
        r.qcd_single = qcd.ir.real();
        r.qcd_finite = qcd.finite.real();
        // On the final singlet (T3 + T4) B = 0, including W- beams
        // for which leg 3 is the antiquark.
        r.color[5] = -4.L/3 * r.born;
    }
#else
#ifdef HC_HAS_CHARGED_BOSON_KERNEL
    static const charged_boson_kernel kernel(sm, hc_key, model_ew_inputs(sm));
    const auto ew = charged_boson_project::process(kernel, roots, z, hc_spin_workers).average();
#else
    const auto ew = charged_boson_project::process(sm, hc_key, roots, z).average();
#endif
    r.born = ew.born;
    r.ew_single = ew.ir.real();
    r.ew_finite = ew.interference.real();
#endif
    return r;
}

} // namespace hepcat::sm_loop
