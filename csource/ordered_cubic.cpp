#include "ordered_retained.hpp"
#include "generation_sew.hpp"
#include "continuations.hpp"

#include <algorithm>

namespace hepcat {
using namespace pole_fit;

namespace {
bool polarization_normalization(Algebra& a, Id id) {
    const auto& bracket = a.node(id);
    if (bracket.head != "SpinorChain" || bracket.args.size() != 2) return false;
    const auto& left = a.node(bracket.args.front());
    const auto& right = a.node(bracket.args.back());
    if (left.head != "Spinor" || right.head != "Spinor" ||
        left.args.size() != 3 || right.args.size() != 3) return false;
    const Id xi = a.atom("\"Xi\""), helicity = a.atom("\"Helicity\"");
    return ((left.args[0] == xi && right.args[0] == helicity) ||
            (left.args[0] == helicity && right.args[0] == xi)) &&
           left.args[1] == right.args[1] && left.args[2] == right.args[2];
}

// Find the first pole of this product and rule out any unprotected
// denominator besides the external polarization normalizations.
std::optional<std::size_t> first_cut(Algebra& a, Id root, const std::map<Id, std::size_t>& index) {
    std::optional<std::size_t> first;
    std::set<Id> seen;
    auto scan = [&](auto self, Id id) -> bool {
        if (!seen.insert(id).second || leg_independent_scalar(a, id)) return true;
        const auto& n = a.node(id);
        if (n.head == "Power") {
            mpq_class power;
            if (!a.number(n.args[1], power) || power.get_den() != 1) return false;
            if (power < 0) {
                if (power != -1) return false;
                const auto pole = index.find(canonical_propagator(a, n.args[0]));
                if (pole == index.end()) return polarization_normalization(a, n.args[0]);
                if (!first || pole->second < *first) first = pole->second;
                return true;
            }
        }
        return std::all_of(n.args.begin(), n.args.end(), [&](Id child) { return self(self, child); });
    };
    if (!scan(scan, root)) return {};
    return first;
}

// Continue a maximal set of compatible cuts by sewing the on-shell cubic
// amplitudes and contracting their internal little-group indices. In a common
// polarization frame, assign each continuation to its first physical pole.
// A group then has zero residue on every earlier pole. The single-cut lower
// amplitudes, which are independent inputs, determine each group's weight.
std::optional<Id> fit_ordered_cubic_cuts(Algebra& a, const amplitude& process, const model& vertices,
                                        const std::vector<cut>& cuts, const samples& controls,
                                        const samples& audit, factorization_report& report) {
    using namespace generation;
    std::vector<plan> plans;
    try {
        plans = maximal_cut_plans(vertices, process.particles(), 16384);
    } catch (const std::length_error&) {
        return {};
    }
    if (plans.empty()) return {};
    std::map<Id, std::size_t> index;
    for (std::size_t i = 0; i < cuts.size(); ++i)
        index.emplace(canonical_propagator(a, cuts[i].propagator), i);
    std::vector<ids> groups(cuts.size());
    const auto masses = process.external_masses();
    Algebra tree(&vertices.algebra());
    ids tree_masses;
    for (const auto& m : masses) tree_masses.push_back(tree.parse(m));
    tree.setKinematics(tree_masses, {});
    // The arenas share repeated spinor chains and model factors. Counting
    // their expanded leaves across all trees overestimates working memory.
    const auto initial_tree_size = tree.size(), initial_output_size = a.size();
    constexpr std::size_t node_budget = 262144;
    for (const auto& topology : plans) {
        const Id raw = sew(tree, vertices, process.particles(), topology, false, false, false, true);
        if (tree.cost(raw) > 1000000) return {};
        const Id word = validation_detail::import_expression(a, amp_expression(tree, raw, masses));
        if ((tree.size() - initial_tree_size) + (a.size() - initial_output_size) > node_budget)
            return {};
        if (word == a.integer(0)) continue;
        const auto first = first_cut(a, word, index);
        if (!first) return {};
        groups[*first].push_back(word);
    }
    Id retained = a.integer(0);
    for (std::size_t i = 0; i < cuts.size(); ++i) {
        const auto& c = cuts[i];
        if (groups[i].empty()) {
            if (!agrees(a, c, retained, controls, 17041, report)) return {};
            continue;
        }
        const Id direction = a.add(std::move(groups[i]));
        std::optional<mpq_class> scale;
        for (unsigned j = 0; j < 16 && !scale; ++j) try {
            const auto r = residue_sample(a, c.shell, {c.target, retained, direction}, 49211 + j, controls.front());
            ++report.training_samples;
            if (r[2] != 0) scale = (r[0] - r[1]) / r[2];
        } catch (const residue_singular&) {}
        // A group can have a vanishing residue on its first cut while
        // carrying a necessary later pole. Keep its cubic normalization
        // provisionally and require every subsequent cut to verify it.
        const Id next = a.add({retained, a.mul({a.exact(scale.value_or(1)), direction})});
        if (!agrees(a, c, next, controls, 17041, report)) return {};
        retained = next;
        ++report.retained_updates;
    }
    for (const auto& c : cuts)
        if (!agrees(a, c, retained, audit, 71681, report)) return {};
    report.candidates += plans.size();
    return retained;
}

} // namespace

std::vector<Id> ordered_cubic_candidates(Algebra& a, const amplitude& process, const model& vertices,
    const std::vector<cut>& cuts, const std::vector<int>& vectors, const std::vector<int>& weights,
    const std::vector<int>& spectators, bool cyclic, const samples& controls, const samples& audit,
    factorization_report& report) {
    if (spectators.empty()) return {};
    const auto retained = fit_ordered_cubic_cuts(a, process, vertices, cuts, controls, audit, report);
    if (!retained) return {};

    std::vector<int> null_vectors;
    for (int leg : vectors)
        if (a.masses()[leg - 1] == a.integer(0)) null_vectors.push_back(leg);
    for (int spectator : spectators) {
        std::map<Id, reference_choice> choices;
        for (int leg : null_vectors) {
            const Id side = a.atom(weights[leg - 1] > 0 ? "\"Square\"" : "\"Angle\"");
            const Id xi = a.call("Spinor", {a.atom("\"Xi\""), side, a.integer(leg)});
            choices.emplace(xi, reference_choice{leg, spectator, true});
        }
        const Id physical = replace_external_references(a, *retained, choices);
        // A spectator normalization can repeat a tree propagator. Check the
        // assembled Laurent coefficient and absence of a higher pole on every
        // cut, as well as vanishing degree at infinity in this physical chart.
        if (!ordered_cubic_boundary(a, physical, weights, cuts) ||
            !std::all_of(cuts.begin(), cuts.end(), [&](const cut& c) {
                return agrees(a, c, physical, audit, 59671, report);
            })) continue;
        if (cyclic && null_vectors.size() > 1) {
            for (auto& entry : choices) {
                auto& choice = entry.second;
                auto it = std::find(null_vectors.begin(), null_vectors.end(), choice.emitter);
                choice.target = null_vectors[(it - null_vectors.begin() + 1) % null_vectors.size()];
                choice.physical = false;
            }
            const Id image = replace_external_references(a, *retained, choices);
            const amp_expression alternate(a, image, process.external_masses());
            const amp_expression witness(a, physical, process.external_masses());
            identity_check_options checks;
            checks.samples = 32;
            checks.seed = 53987;
            if (witness.check_identity(alternate, checks).passed()) {
                validation_parameter_points assignments;
                for (const auto& p : audit) {
                    assignments.emplace_back();
                    for (const auto& [parameter, value] : p)
                        assignments.back().emplace_back(a.format(parameter), a.format(a.exact(value)));
                }
                const auto poles = validation_detail::validation_inventory(a, process, alternate, false);
                if (validation_detail::locality_status(a, poles, assignments, 68321) == check_outcome::pass)
                    return {image, physical};
            }
        }
        return {physical};
    }
    return {};
}
} // namespace hepcat
