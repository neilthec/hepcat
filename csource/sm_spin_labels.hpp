#pragma once
#include "loop_sewing.hpp"
#include "model.hpp"
#include <stdexcept>

namespace hepcat::sm_loop::spin_labels {
using field = std::string;

// Identify a massless vector by its pair of helicity labels. An unsuffixed
// species such as W+ is distinct from a polarization label such as A.+.
inline field resolve(const model& sm, const loop_sewing::planner& plan, const field& name) {
    for (const auto& p : sm.particles()) {
        const bool paired = p.name != p.antiname &&
            plan.internal_field(p.name) == plan.internal_field(p.antiname);
        if (paired) {
            if (p.name.substr(0,p.name.size()-2) == name) return p.name;
            if (p.name == name || p.antiname == name)
                throw std::invalid_argument("Select both helicities by omitting the suffix on " + name);
        } else if (p.name == name || p.antiname == name) return name;
    }
    throw std::invalid_argument("Unknown decay particle " + name);
}

inline std::vector<int> spins(const model_particle& p, const field& name) {
    if (p.mass != "0" || p.spin2 == 0) {
        std::vector<int> h;
        for (int i = -p.spin2; i <= p.spin2; i += 2) h.push_back(i);
        if (!h.empty()) return h;
    } else if (p.spin2 == 2) {
        return {-2,2};
    } else if (p.spin2 == 1 && (p.auxiliary == "L" || p.auxiliary == "R")) {
        // An outgoing antiparticle has the opposite helicity.
        return {(p.name == name) == (p.auxiliary == "L") ? -1 : 1};
    }
    throw std::invalid_argument("Unsupported helicities for " + name);
}

} // namespace hepcat::sm_loop::spin_labels
