#pragma once

#include "host_virtual.hpp"
#if defined(HC_BOSON_PAIR)
#include "boson_pair.hpp"
#if defined(HC_QCD_ONLY) || defined(HC_RUNNING_YUKAWA)
#include "sm_boson_pair_event.hpp"
#endif
#ifdef HC_RUNNING_YUKAWA
#include "sm_yukawa.hpp"
#endif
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
#ifdef HC_BOSON_INVERSE
    // The exchanged pair can be ordered either way. Apply the angle
    // reversal only here. Radiation is generated in the target frame.
    z*=HC_BOSON_INVERSE;
#endif
#if defined(HC_BOSON_PAIR)
#if defined(HC_QCD_ONLY) || defined(HC_RUNNING_YUKAWA)
    // Use the same sewn all-spin tensors as boson_pair::evaluate. Avoid
    // evaluating weak boxes for a comparison at one specified QCD order.
    static const auto in=model_ew_inputs(sm);
    static const auto mode=boson_pair_detail::order(sm,hc_key,hc_field);
    static const auto limit=boson_pair_detail::threshold(sm,in,mode);
    static const auto pair=[](const model& m) {
#ifdef HC_RUNNING_YUKAWA
        const auto y=running_yukawas::at(m,hc_yukawa_scale);
        const auto f=sew_boson_pair_qcd(m,hc_key,hc_field,y);
#else
        const auto f=boson_pair_detail::all_spins(m,hc_key,hc_field);
#endif
        return std::pair{moment_detail::prepared_tensor(f.tree),moment_detail::prepared_tensor(f.qcd)};
    }(sm);
#ifndef HC_QCD_ONLY
    static const auto weak=[](const model& m) {
        const auto f=boson_pair_detail::all_spins(m,hc_key,hc_field);
        return std::pair{moment_detail::prepared_tensor(f.tree),moment_detail::prepared_tensor(f.ew)};
    }(sm);
#endif
    unsigned spins=0;
    boson_pair_detail::evaluate_event(sm,in,mode,limit,model_alpha_s(sm),roots*roots,z,in.scale,
        [&](const auto&,auto,auto& event,const auto& shifts,const auto& args) {
            const auto b=event.evaluate(pair.first,{},args).finite;
            const auto v=event.evaluate(pair.second,{},args);
            r.born+=std::norm(b);
            r.qcd_single+=2*std::real(std::conj(b)*v.ir);
            r.qcd_finite+=2*std::real(std::conj(b)*v.finite);
#ifndef HC_QCD_ONLY
            const auto b0=event.evaluate(weak.first,{},args).finite;
            const auto ew=event.evaluate(weak.second,shifts,args);
            r.ew_born+=std::norm(b0);
            r.ew_single+=2*std::real(std::conj(b0)*ew.ir);
            r.ew_finite+=2*std::real(std::conj(b0)*ew.finite);
#endif
            ++spins;
        });
    const auto normalization=4.L*sm.particle(hc_field).color/spins;
    r.born*=normalization;
    r.qcd_single*=normalization;
    r.qcd_finite*=normalization;
    r.ew_born*=normalization;
    r.ew_single*=normalization;
    r.ew_finite*=normalization;
    r.color[5]=-4.L/3*r.born;
#else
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
#ifdef HC_BOSON_TRANSFER
        r.color[4] = -4.L/3 * r.born;
#else
        r.color[5] = -4.L/3 * r.born;
#endif
    }
#endif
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
#ifdef HC_BOSON_INVERSE
    for (auto v:{&r.born,&r.ew_born,&r.ew_finite,&r.ew_single,&r.ew_double,
                 &r.qcd_finite,&r.qcd_single,&r.qcd_double}) *v*=hc_virtual_ratio;
    // This color singlet is now on the incoming fermion pair.
    r.color[0]=hc_virtual_ratio*r.color[5];
    r.color[5]=0;
#endif
    return r;
}

} // namespace hepcat::sm_loop
