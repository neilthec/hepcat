#pragma once
#include "model.hpp"
#include <stdexcept>

namespace hepcat::sm_loop::pair_detail::charged {
// With diagonal mixing each up-type quark has one charged partner.
// Do not silently select one generation in a model with several partners.
inline const model_particle& down_partner(const model& sm,const model_particle& up) {
    const model_particle* match=nullptr;
    for (const auto& v:sm.vertices()) {
        if (v.legs.size()!=3 || v.legs[0]!=up.name || v.legs[2]!="W-") continue;
        const auto& f=sm.particle(v.legs[1]);
        if (match || up.spin2!=1 || f.spin2!=1 || up.color!=3 || f.color!=3 ||
            up.mass=="0" || f.mass=="0" || f.antiname!=v.legs[1])
            throw std::invalid_argument("Expected a single charged quark doublet");
        match=&f;
    }
    if (!match) throw std::invalid_argument("Missing up-type charged current");
    return *match;
}
} // namespace hepcat::sm_loop::pair_detail::charged
