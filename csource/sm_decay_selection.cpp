#include "sm_decay_selection.hpp"
#include "loop_sewing.hpp"
#include "model.hpp"
#include "validation_numeric.hpp"
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace hepcat::sm_loop {
namespace {
using field = std::string;

// Identify a massless vector by its pair of helicity labels. An unsuffixed
// species such as W+ is distinct from a polarization label such as A.+.
field resolve(const model& sm, const loop_sewing::planner& plan, const field& name) {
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

std::vector<int> spins(const model_particle& p, const field& name) {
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

decay_rule select(int parent_spin2, int h1, int h2, bool symmetric_bosons) {
    // In the parent rest frame take daughter 1 along +z. The two outgoing
    // helicities contribute with opposite signs to the same rotation.
    const int m = std::abs(h1 - h2);
    if (m > parent_spin2 || (parent_spin2 - m) % 2 != 0)
        return decay_rule::angular_momentum;
    // For equal helicities a half-turn exchanges the directions and acts
    // by (-1)^J on the parent with m = 0. A symmetric pair cannot be odd.
    if (symmetric_bosons && h1 == h2 && parent_spin2 % 4 == 2)
        return decay_rule::identical_bosons;
    return decay_rule::allowed;
}
} // namespace

decay_selection select_decay(const model& sm, const field& parent,
                             const field& first, const field& second) {
    const loop_sewing::planner plan(sm);
    const auto P = resolve(sm,plan,parent);
    const auto a = resolve(sm,plan,first), b = resolve(sm,plan,second);
    const auto& p = sm.particle(P);
    const auto& u = sm.particle(a);
    const auto& v = sm.particle(b);
    const auto values = validation::model_parameters(sm);
    auto mass = [&](const model_particle& particle) {
        if (particle.mass == "0") return 0.L;
        const auto z = values.at(particle.mass);
        if (z.imag() != 0 || !(z.real() > 0) || !std::isfinite(z.real()))
            throw std::invalid_argument("Expected positive model mass for " + particle.name);
        return z.real();
    };
    if (!(mass(p) > mass(u) + mass(v)))
        throw std::invalid_argument("Selection requires an open on-shell two-body decay");

    decay_selection result;
    loop_sewing::options opt;
    opt.proper_only = true;
    plan.for_each_configuration({P,plan.conjugate(a),plan.conjugate(b)},
        [&](const loop_sewing::configuration&) { ++result.products; return true; }, opt);
    if (!result.products) throw std::invalid_argument("No proper products for this decay");

    // In a singlet decay the two octets have the unique symmetric color
    // tensor delta(a,b). Avoid the Bose exclusion for other color channels.
    const bool symmetric = a == b && u.spin2 % 2 == 0 && p.color == 1 &&
                           (u.color == 1 || u.color == 8);
    const auto h1 = spins(u,a), h2 = spins(v,b);
    for (int i : h1) for (int j : h2)
        result.states.push_back({i,j,select(p.spin2,i,j,symmetric)});
    if (std::none_of(result.states.begin(),result.states.end(),
                     [](const decay_spin& h) { return h.rule == decay_rule::allowed; })) {
        Algebra arena(&sm.algebra());
        result.zero.emplace(arena,arena.integer(0),std::vector<field>{p.mass,u.mass,v.mass});
    }
    return result;
}
} // namespace hepcat::sm_loop
