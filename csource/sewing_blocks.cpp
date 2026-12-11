#include "sewing_blocks.hpp"
#include "generation_current.hpp"
#include "generation_sew.hpp"
#include "high_energy_chart.hpp"
#include "native_fit.hpp"
#include "pole_fit.hpp"

#include <algorithm>
#include <array>
#include <set>

namespace hepcat::generation {
namespace {
using ids = std::vector<Id>;
using legs = std::vector<std::string>;

legs set_masses(Algebra& a, const model& m, const legs& external) {
    ids masses;
    legs names;
    for (const auto& leg : external) {
        names.push_back(m.particle(leg).mass);
        masses.push_back(a.parse(names.back()));
    }
    a.setKinematics(masses, {});
    return names;
}

// Learn C4 = A4 - sum(exchanges) - existing contacts. Use a local basis,
// never an expression that contains a pole or an internal spinor. Normalize
// with the model's own couplings before solving for rational coefficients.
std::optional<amp_expression> match_block(const model& m, const model& lower, const legs& p,
                                          std::array<mpq_class,3>* open) {
    Algebra a(&m.algebra());
    auto names = set_masses(a, m, p);
    auto trees = spinor_tree_plans(m, p);
    resolve_diagram_colors(trees, m, p);
    ids raw;
    // Three pairings of four vector dyads for each type of exchanged
    // polarization sum. A scalar-vector contact can already be present.
    std::array<ids, 7> groups;
    for (const auto& tree : trees) {
        if (tree.terms.empty()) continue;
        const auto& term = tree.terms.front();
        const Id value = sew_four_point_current(a, m, p, tree);
        raw.push_back(value);
        if (term.edges.empty()) {
            groups.back().push_back(value);
            continue;
        }
        auto basis = vector_contact_basis(a, m, p, tree);
        if (basis.empty()) continue;
        if (basis.size() != 3 || term.edges.size() != 1) return {};
        const unsigned offset = m.particle(term.edges.front().particle_a).mass == "0" ? 3 : 0;
        for (unsigned j = 0; j < 3; ++j) groups[offset+j].push_back(basis[j]);
    }
    ids roots{validation_detail::import_expression(a, lower.retrieve_amplitude(p)), a.add(std::move(raw))};
    if (open && (groups[0].empty() || !groups[3].empty() || !groups[6].empty())) return {};
    for (auto& group : groups)
        if (!group.empty()) roots.push_back(a.add(std::move(group)));
    if (roots.size() == 2) return {};
    fit_detail::sparse_system system(roots.size() - 2);
    const auto fit = pole_fit::model_points(a, m, roots, {831, 835});
    if (fit.empty()) return {};
    for (const auto& point : fit) {
        unsigned accepted = 0;
        for (unsigned j = 0; j < 32 && accepted < 6; ++j) try {
            auto sample = external_point_components(a, roots, 93831+j, point);
            for (unsigned k = 0; k < 4; ++k) {
                std::vector<mpq_class> row;
                for (std::size_t i = 2; i < sample.size(); ++i) row.push_back(sample[i][k]);
                if (!system.add(row, 0, sample[0][k] - sample[1][k])) return {};
            }
            ++accepted;
        } catch (const residue_singular&) {}
        if (accepted < 6) return {};
    }
    if (!system.rank()) return {};
    const auto weights = system.solution();
    ids terms;
    for (std::size_t j = 0; j < weights.size(); ++j)
        if (weights[j] != 0) terms.push_back(a.mul({a.exact(weights[j]),roots[2+j]}));
    const Id correction = a.add(std::move(terms));
    const Id result = a.add({roots[1], correction});
    const auto controls = pole_fit::model_points(a, m, roots, {911, 923}, true);
    if (controls.empty()) return {};
    for (const auto& point : controls) {
        unsigned accepted = 0;
        for (unsigned j = 0; j < 32 && accepted < 4; ++j) try {
            if (!equal_at_external_point(a, {{roots.front(),result}}, 51355+j, point)) return {};
            ++accepted;
        } catch (const residue_singular&) {}
        if (accepted < 4) return {};
    }
    if (open) std::copy_n(weights.begin(), open->size(), open->begin());
    return amp_expression(a, correction, names);
}

// The all-massive quartets occur as ordinary model vertices. A quartet
// with a massless leg needs its external polarization or the attached
// current. Determine the contact in the original cubic slot order and
// contract it once per bridge, even when both helicities are represented.
Id attach_open_contact(Algebra& a, const matched_vertices& blocks, const legs& p, const plan& tree, Id base) {
    if (blocks.open_contacts.empty()) return base;
    const auto& m = blocks.vertices;
    const auto& t = tree.terms.front();
    using weights = std::array<mpq_class,3>;
    std::map<std::size_t,weights> selected;
    for (std::size_t j = 0; j < t.edges.size(); ++j) {
        const auto& edge = t.edges[j];
        const auto& carrier = m.particle(edge.particle_a);
        if (carrier.mass == "0" || carrier.spin2 != 2) continue;
        for (const auto& assignment : tree.terms) {
            legs slots;
            for (auto endpoint : {edge.a, edge.b}) {
                const auto& v = assignment.vertices.at(endpoint);
                const auto& row = m.vertices()[v.row];
                if (v.slots.size() != 3) break;
                for (unsigned k = 0; k < 3; ++k)
                    if (v.slots[k] != -int(j+1) && m.particle(row.legs[k]).spin2 == 2)
                        slots.push_back(row.legs[k]);
            }
            if (slots.size() != 4) continue;
            std::sort(slots.begin(), slots.end());
            const auto match = blocks.open_contacts.find(slots);
            if (match == blocks.open_contacts.end()) continue;
            const auto existing = selected.emplace(j,match->second);
            if (!existing.second && existing.first->second != match->second)
                throw std::invalid_argument("Incompatible open helicity continuations");
        }
    }
    if (selected.empty()) return base;
    std::vector<std::size_t> bridges;
    const auto basis = vector_contact_basis(a, m, p, tree, true, true, &bridges);
    // sew() contributes one minus sign per remaining exchange.
    const int sign = (t.edges.size()-1) % 2 ? -1 : 1;
    ids terms{base};
    for (std::size_t k = 0; k < bridges.size(); ++k) {
        auto i = selected.find(bridges[k]);
        if (i == selected.end()) continue;
        for (unsigned j = 0; j < 3; ++j)
            if (i->second[j] != 0) terms.push_back(a.mul({a.exact(sign*i->second[j]), basis.at(3*k+j)}));
        selected.erase(i);
    }
    if (!selected.empty()) throw std::invalid_argument("Unresolved open vector attachment");
    return a.add(std::move(terms));
}
} // namespace

std::optional<matched_vertices> match_vector_blocks(const model& m, const model& lower) {
    if (m.is_feynman() || lower.is_feynman() || m.parameter_scope() != lower.parameter_scope()) return {};
    if (std::any_of(m.vertices().begin(), m.vertices().end(),
                    [](const auto& v) { return v.legs.size() > 4; })) return {};
    matched_vertices result{m, 0, {}};
    std::set<legs> seen;
    for (const auto& row : lower.vertices()) {
        if (row.legs.size() != 4 || row.pending_constructive_derivation) continue;
        unsigned vectors = 0, light = 0;
        bool supported = true;
        for (const auto& leg : row.legs) {
            const auto& p = m.particle(leg);
            if (p.color != 1 || (p.spin2 != 0 && p.spin2 != 2)) supported = false;
            light += p.mass == "0";
            vectors += p.spin2 == 2;
        }
        if (!supported || (vectors != 2 && vectors != 4) || (light && (vectors != 4 || light > 2))) continue;
        legs key = row.legs;
        std::sort(key.begin(), key.end());
        if (!seen.insert(key).second) return {};
        std::array<mpq_class,3> coefficients;
        auto local = match_block(m, lower, row.legs, light ? &coefficients : nullptr);
        if (!local || local->str() == "0") continue;
        if (light) result.open_contacts.emplace(key, coefficients);
        else result.vertices = add_local_remainder(result.vertices, row.legs, *local);
        ++result.corrections;
    }
    if (!result.corrections) return {};
    return result;
}

amp_expression sew_matched_trees(const matched_vertices& blocks, const legs& p, std::size_t& tree_count) {
    const model& m = blocks.vertices;
    if (m.is_feynman() || p.size() < 5)
        throw std::invalid_argument("Expected a matched constructive model and five or more legs");
    auto plans = spinor_tree_plans(m, p);
    resolve_diagram_colors(plans, m, p);
    Algebra destination;
    auto names = set_masses(destination, m, p);
    ids terms;
    for (const auto& tree : plans) {
        if (tree.terms.empty()) continue;
        Algebra scratch(&m.algebra());
        set_masses(scratch, m, p);
        const auto value = sew(scratch, m, p, tree, false, true, true, true, true);
        const amp_expression term(scratch, attach_open_contact(scratch, blocks, p, tree, value), names);
        terms.push_back(validation_detail::import_expression(destination, term));
    }
    tree_count = terms.size();
    return amp_expression(destination, destination.add(std::move(terms)), names);
}
} // namespace hepcat::generation
