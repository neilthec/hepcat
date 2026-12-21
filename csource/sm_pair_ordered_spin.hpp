#pragma once
#include "sm_pair_ordered.hpp"
#include "sm_pair_weak_inputs.hpp"
#include "sm_pair_virtual_spin.hpp"

namespace hepcat::sm_loop::pair_detail {
// Build all physical external wave functions before crossing. A
// spacelike current requires no analytic continuation of external
// helicities or square roots. Only its invariant and momentum change.
struct ordered_spin {
    using S=photon_detail::scalar;
    two_mass_parameters<S> k;
    virtual_spin<S> spin;
    ordered_spin(const pairing& x,Algebra& a)
        :k(weak_inputs(x.sm,x.beam,x.field,a,S(a,a.atom("LoopS")),
                       [&](Id i){return S(a,i);},x.isolate)),
         spin(k,S(a,a.atom("LoopCosTheta")),x.helicity) {
        if (!x.exchange_rows) return;
        if (x.beam!=x.field || !x.isolate || x.sm.particle(x.beam).mass=="0")
            throw std::invalid_argument("Expected one ordered massive elastic current");
        std::swap(spin.initial.left,spin.final.left);
        std::swap(spin.initial.row,spin.final.row);
        const auto incident=spin.L;
        spin.L=spin.p-spin.Q;
        spin.Q=spin.p-incident;
        spin.spacelike_pair=true;
        spin.incident_s=k.s;
        k.s=-2*spin.ki*spin.kf*(1-spin.z);
    }
    ordered_spin(const ordered_spin&)=delete;
    ordered_spin& operator=(const ordered_spin&)=delete;
};
} // namespace hepcat::sm_loop::pair_detail
