#pragma once
#include "model.hpp"
#include <stdexcept>

namespace hepcat::sm_loop::pair_detail::charged {
struct quark_doublet {
    const model_particle& partner;
    std::string link;
};
// With diagonal mixing each fermion has one charged partner.
// Do not silently select one generation in a model with several partners.
inline quark_doublet charged_partner(const model& sm,const model_particle& q) {
    std::string link;
    const model_particle* match=nullptr;
    for (const auto& v:sm.vertices()) {
        if (v.legs.size()!=3 || v.legs[0]!=q.name || (v.legs[2]!="W-" && v.legs[2]!="W+")) continue;
        const auto& f=sm.particle(v.legs[1]);
        if (match || q.spin2!=1 || f.spin2!=1 || q.color!=f.color ||
            (q.color!=1 && q.color!=3) || f.antiname!=v.legs[1])
            throw std::invalid_argument("Expected a single charged doublet");
        match=&f;
        link=v.legs[2];
    }
    if (!match) throw std::invalid_argument("Missing charged current");
    return {*match,link};
}

inline quark_doublet transition(const model& sm,const model_particle& q) {
    const auto out=charged_partner(sm,q);
    if (q.color!=3 || q.mass=="0" || out.partner.mass=="0")
        throw std::invalid_argument("Expected a single massive charged quark doublet");
    return out;
}

inline const model_particle& down_partner(const model& sm,const model_particle& up) {
    const auto pair=transition(sm,up);
    if (pair.link!="W-") throw std::invalid_argument("Missing up-type charged current");
    return pair.partner;
}
} // namespace hepcat::sm_loop::pair_detail::charged
