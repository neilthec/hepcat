#pragma once
#include "host_virtual.hpp"
#ifdef HC_QUARK_LEPTONS
#include "quark_leptons.hpp"
#elif defined(HC_NEUTRAL_TRANSFER)
#include "neutral_transfer.hpp"
#elif defined(HC_QUARK_PAIR)
#include "quark_pair.hpp"
#include "selection.hpp"
#elif defined(HC_SEMILEPTONIC_CURRENT)
#include "semileptonic_current.hpp"
#elif defined(HC_LEPTONIC_CURRENT)
#include "leptonic_current.hpp"
#elif defined(HC_ELASTIC_PAIR)
#include "elastic_pair.hpp"
#elif defined(HC_EXCHANGE_PAIR)
#include "exchange_pair.hpp"
#endif

namespace hepcat::sm_loop {

#ifdef HC_QUARK_PAIR
// Physical order q1 qbar2 -> q3 qbar4. Reverse the charges on legs
// 1 and 2. The singlet and octet tensors in quark_pair have squared
// norms 9 and 2. In this basis T1.T2 has eigenvalues -4/3 and 1/6.
// Acting on the singlet, T1.T3 gives minus the octet. Its other
// column follows from hermiticity and the same two eigenvalues.
// Color conservation then fixes T1.T4. Include the Born interference
// between the two coupling orders before inserting these operators.
inline std::array<long double,6> quark_color_products(const model& sm,const quark_pair_result& event) {
    long double ss=0,so=0,oo=0;
    for (const auto& h:event.amplitudes) {
        const auto s=h.electroweak.singlet+h.strong.singlet;
        const auto o=h.electroweak.octet+h.strong.octet;
        ss+=s*s;
        so+=s*o;
        oo+=o*o;
    }
    // Four initial spin combinations and nine initial colors.
    const auto c12=(-12*ss+oo/3)/36;
    const auto c13=(-4*so-7*oo/3)/36;
    const auto c14=( 4*so-2*oo/3)/36;
    if (quark_pair_project::channel==quark_channel::transfer ||
        quark_pair_project::channel==quark_channel::weak_transfer) {
        // Rotate all six dipoles with the external endpoints, after
        // crossing. Equal orientations put the two incident ends on
        // opposite sides of the original singlet/octet contractions.
        auto particle=[&](const std::string& x){return sm.particle(x).name==x;};
        const bool like=particle(quark_pair_project::beam)==particle(quark_pair_project::field);
        return like?std::array<long double,6>{c14,c12,c13,c13,c12,c14}:
                    std::array<long double,6>{c13,c12,c14,c14,c12,c13};
    }
    return {c12,c13,c14,c14,c13,c12};
}
#endif

// Each compiled integration project fixes the model and external fields.
// The tree and virtual coefficients already include the spin and color
// averages, the relative signs between pairings and any s/t interference.
inline host_virtual fermion_virtual(const hepcat::model& sm,long double roots,long double z) {
#if defined(HC_QUARK_LEPTONS)
    static quark_leptons_project::process p(sm,hc_key,hc_field);
#elif defined(HC_NEUTRAL_TRANSFER)
    static neutral_transfer_project::process p(sm,hc_key,hc_last);
#elif defined(HC_QUARK_PAIR)
    static quark_pair_project::process p(sm,quark_pair_project::beam,
        quark_pair_project::field,quark_pair_project::channel);
#elif defined(HC_SEMILEPTONIC_CURRENT)
    const bool quarks=sm.particle(hc_key).color==3;
    static semileptonic_current_project::process p(sm,hc_key,quarks?sm.antiparticle(hc_last):hc_field);
#elif defined(HC_LEPTONIC_CURRENT)
    static leptonic_current_project::process p(sm,hc_key,sm.antiparticle(hc_last));
#elif defined(HC_ELASTIC_PAIR)
    static elastic_pair_project::process p(sm,hc_key);
#elif defined(HC_EXCHANGE_PAIR)
    static exchange_pair_project::process p(sm,hc_key,hc_field);
#else
#error "Expected a four-fermion SPINAS project"
#endif
    p.set_kinematics(roots*roots,z);
    const auto& result=p.result();
    host_virtual v;
    v.born=p.amp2();
#ifdef HC_QUARK_PAIR
    // The two mixed orders contain both photon and gluon singularities.
    // Group e^6 separately from e^4 gs^2, e^2 gs^4 and gs^6. Only their
    // sum can be combined with the radiation from the full Born amplitude.
    const auto& terms=result.average.virt;
    const auto& ew=terms[0];
    const auto strong=terms[1]+terms[2]+terms[3];
    if (result.singlet_norm==9) v.color=quark_color_products(sm,result);
    else if (result.singlet_norm==3) v.color[4]=-4.L/3*v.born;
#elif defined(HC_QUARK_LEPTONS)
    const auto& ew=result.ew;
    const auto& strong=result.strong;
    v.color[0]=-4.L/3*v.born;
#elif defined(HC_NEUTRAL_TRANSFER)
    const auto& ew=result.ew;
    const auto& strong=result.strong;
    // The colored line spans legs 2 and 4. Pair order 12,13,14,23,24,34.
    if (sm.particle(hc_last).color==3) v.color[4]=-4.L/3*v.born;
#elif defined(HC_SEMILEPTONIC_CURRENT)
    const auto& ew=result.ew;
    const auto& strong=result.qcd;
    // Choose the incident (1,2) or outgoing (3,4) color dipole.
    v.color[quarks?0:5]=-4.L/3*v.born;
#else
    const auto& ew=result.virt;
#endif
    v.ew_finite=ew.finite.real();
    v.ew_single=ew.ir.real();
#if defined(HC_QUARK_PAIR) || defined(HC_SEMILEPTONIC_CURRENT) || defined(HC_NEUTRAL_TRANSFER) || defined(HC_QUARK_LEPTONS)
    v.qcd_finite=strong.finite.real();
    v.qcd_single=strong.ir.real();
#endif
    return v;
}

} // namespace hepcat::sm_loop
