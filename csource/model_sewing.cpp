#include "amplitude.hpp"
#include "generation_current.hpp"
#include "generation_plan.hpp"
#include "generation_sew.hpp"
#include "reduce.hpp"
#include "pole_fit.hpp"
#include "color_basis.hpp"
#include "native_fit.hpp"

#include <algorithm>
#include <map>
#include <set>

namespace hepcat {
namespace {
using cut_key = std::pair<std::vector<int>, std::string>;

// A labeled split has two equivalent descriptions. Make it independent of
// edge orientation, and keep distinct species even when their masses agree.
bool reversed(const generation::edge& edge, std::size_t n) {
    return edge.legs.size() * 2 > n || (edge.legs.size() * 2 == n && edge.legs.front() != 1);
}
const std::string& incoming_species(const generation::edge& edge, std::size_t n) {
    return reversed(edge, n) ? edge.particle_b : edge.particle_a;
}
cut_key cut_of(const generation::edge& edge, std::size_t n) {
    auto side = edge.legs;
    if (reversed(edge, n)) {
        std::vector<int> other;
        for (int i = 1; i <= static_cast<int>(n); ++i)
            if (!std::binary_search(side.begin(), side.end(), i)) other.push_back(i);
        side = std::move(other);
    }
    return {std::move(side), std::min(edge.particle_a, edge.particle_b)};
}

struct block_cut {
    std::vector<std::size_t> channels, trees;
    std::set<std::string> channel_species, tree_species;
    bool complete = true;
    int spin2 = 0;
};
} // namespace

// Partition the model's tree topologies before forming spin polynomials. A
// complete pair of lower amplitudes already sums the trees on both sides of
// its cut. Use that product once, substitute nothing on intersecting groups,
// and retain all elementary trees left over, including local vertices and
// junctions with no internal fermion. This does not assume an Abelian theory.
amp_expression amplitude::sew_model_trees(bool use_blocks, construction_report& report) const {
    const model& vertices = *vertices_model_;
    const model& lower = *channels_model_;
    const auto n = particles_.size();
    auto trees = generation::diagram_plans(vertices, particles_);
    generation::resolve_diagram_colors(trees, vertices, particles_);
    std::map<cut_key, block_cut> groups;
    std::vector<generation::plan> channels;
    if (use_blocks && n >= 5) {
        channels = generation::channel_plans(lower, particles_);
        for (std::size_t i = 0; i < channels.size(); ++i) {
            const auto& terms = channels[i].terms;
            if (terms.empty()) continue;
            const auto& edge = terms.front().edges.front();
            const auto key = cut_of(edge, n);
            // A balanced cut uses the shortest available lower amplitudes.
            // Other trees, including asymmetric bosonic branches, remain exact
            // model terms. A null spin-one cut may have two branch-specific
            // continuations, so leave it in the elementary spin sums.
            const auto& particle = lower.particle(edge.particle_a);
            if (key.first.size() != n / 2 || (particle.mass == "0" && particle.spin2 == 2))
                continue;
            if (!std::all_of(terms.begin(), terms.end(), [&](const auto& t) {
                    return cut_of(t.edges.front(), n) == key;
                })) continue;
            auto& group = groups[key];
            group.spin2 = particle.spin2;
            group.channels.push_back(i);
            for (const auto& t : terms) group.channel_species.insert(incoming_species(t.edges.front(), n));
        }
        for (std::size_t i = 0; i < trees.size(); ++i) {
            const auto& terms = trees[i].terms;
            if (terms.empty()) continue;
            // Coherent internal assignments can share a color topology.
            // If only some assignments cross a proposed cut, replacing the
            // whole channel in addition to that intact topology would double count.
            std::map<cut_key, std::size_t> matches;
            for (const auto& term : terms) {
                for (const auto& edge : term.edges) {
                    const auto key = cut_of(edge, n);
                    auto group = groups.find(key);
                    if (group == groups.end()) continue;
                    ++matches[key];
                    group->second.tree_species.insert(incoming_species(edge, n));
                }
            }
            for (const auto& [key, count] : matches) {
                auto& group = groups.at(key);
                if (count == terms.size()) group.trees.push_back(i);
                else group.complete = false;
            }
        }
    }

    std::vector<const block_cut*> priority;
    for (auto& entry : groups)
        if (entry.second.complete && !entry.second.trees.empty() &&
            entry.second.channel_species == entry.second.tree_species)
            priority.push_back(&entry.second);
    std::stable_sort(priority.begin(), priority.end(), [](const auto* l, const auto* r) {
        // A sewn Dirac or Weyl index is linear. Other things equal, contract
        // that index before opening a vector polarization. Prefer larger
        // savings in complete tree evaluations within each class.
        if ((l->spin2 == 1) != (r->spin2 == 1)) return l->spin2 == 1;
        return l->trees.size() > r->trees.size();
    });

    amp_expression sum("0", masses_);
    Algebra& destination = *sum.arena_;
    destination.setKinematics(sum.import_masses(destination), {});
    std::vector<Id> terms;
    std::vector<bool> covered(trees.size());
    const bool refs = references_ != generation_references::keep;
    const bool physical = references_ == generation_references::physical;
    auto sew = [&](const model& source, const generation::plan& plan) {
        // Release temporary contractions for each tree. Only the final
        // spinor word is interned in the shared output arena.
        Algebra scratch(&source.algebra());
        scratch.setKinematics(sum.import_masses(scratch), {});
        const Id root = generation::sew(scratch, source, particles_, plan, false, refs, physical, true, true);
        return amp_expression(scratch, root, masses_).import_into(destination);
    };

    report.sewing_block_products = report.sewing_elementary_trees = 0;
    for (const auto* group : priority) {
        if (std::any_of(group->trees.begin(), group->trees.end(),
                        [&](std::size_t i) { return covered[i]; })) continue;
        std::vector<Id> products;
        try {
            for (const auto i : group->channels) products.push_back(sew(lower, channels[i]));
        } catch (const std::invalid_argument&) {
            // E.g. a fitted lower expression is rational in the spinors
            // of its would-be internal leg. Keep its elementary trees.
            continue;
        } catch (const residue_unsupported&) {
            continue;
        }
        terms.insert(terms.end(), products.begin(), products.end());
        for (const auto i : group->trees) covered[i] = true;
        report.sewing_block_products += products.size();
    }
    for (std::size_t i = 0; i < trees.size(); ++i) {
        if (covered[i]) continue;
        terms.push_back(sew(vertices, trees[i]));
        ++report.sewing_elementary_trees;
    }
    const Id root = destination.add(std::move(terms));
    return amp_expression(destination, root, masses_);
}
// Fit only the missing signed residues of this particular sewn seed. Keep
// local model contacts fixed. All external spin and color components share
// the same coefficients, and fresh validation checks the combined amplitude.
std::optional<amp_expression> amplitude::repair_sewn_residues(const amp_expression& seed,
        const std::vector<int>& colors, factorization_report& report) const {
    Algebra a;
    a.setKinematics(seed.import_masses(a), {});
    const auto inventory = validation_detail::validation_inventory(a, *this, seed, false);
    if (inventory.channels.empty()) return {};
    const Id zero = a.integer(0), root = inventory.final;
    std::vector<Id> targets;
    for (const auto& cut : inventory.channels) targets.push_back(cut.target);
    std::set<Id> propagators;
    for (const auto& cut : inventory.channels) propagators.insert(cut.propagator);
    std::unordered_map<Id,bool> pole_cache;
    auto has_exchange = [&](auto& self, Id value) -> bool {
        if (auto found = pole_cache.find(value); found != pole_cache.end()) return found->second;
        const auto& node = a.node(value);
        mpq_class exponent;
        const bool here = node.head == "Power" && node.args.size() == 2 &&
            a.number(node.args[1], exponent) && exponent < 0 && propagators.count(node.args[0]);
        return pole_cache[value] = here || std::any_of(node.args.begin(), node.args.end(),
            [&](Id child) { return self(self, child); });
    };
    std::set<Id> seen;
    std::vector<Id> directions;
    auto add = [&](Id value) {
        if (value != zero && has_exchange(has_exchange, value) && seen.insert(value).second)
            directions.push_back(value);
    };
    if (a.node(root).head == "Plus") {
        for (Id term : a.node(root).args) add(term);
    } else add(root);
    // Bound the optional proposal. The caller retains its outstanding check
    // if this low-dimensional family cannot represent the missing remainder.
    constexpr std::size_t max_directions = 96;
    if (directions.size() > max_directions) return {};
    const bool colored = std::any_of(colors.begin(), colors.end(), [](int r){ return std::abs(r) > 1; });
    auto fit = [&]() -> std::optional<amp_expression> {
        if (directions.empty() || directions.size() > max_directions) return {};
        std::vector<Id> roots = targets;
        roots.push_back(root);
        roots.insert(roots.end(), directions.begin(), directions.end());
        const auto points = pole_fit::model_points(a, *vertices_model_, roots, {853, 861, 887});
        if (points.empty()) return {};
        color_decomposition components;
        if (colored) components = decompose_color(a, colors, roots);
        else components.coefficients.push_back(roots);
        fit_detail::sparse_system system(directions.size());
        for (unsigned round = 0; round < 6; ++round) {
            const auto rank = system.rank();
            for (const auto& component : components.coefficients) {
                for (std::size_t i = 0; i < targets.size(); ++i) {
                    std::vector<Id> column{component[i]};
                    column.insert(column.end(), component.begin() + targets.size(), component.end());
                    bool sampled = false;
                    for (unsigned retry = 0; retry < 8 && !sampled; ++retry) try {
                        auto chart = 61309 + round * 257 + retry * 4;
                        const auto values = residue_components(a, inventory.channels[i].shell, column,
                                                               chart, points[round % points.size()]);
                        ++report.training_samples;
                        for (unsigned k = 0; k < 4; ++k) {
                            std::vector<mpq_class> row;
                            for (std::size_t j = 2; j < values.size(); ++j) row.push_back(values[j][k]);
                            if (!system.add(row, 0, values[0][k] - values[1][k])) return {};
                        }
                        sampled = true;
                    } catch (const residue_singular&) {}
                    if (!sampled) return {};
                }
            }
            if (round >= 2 && system.rank() == rank) break;
        }
        if (!system.rank()) return {};
        const auto weights = system.solution();
        std::vector<Id> terms{root};
        for (std::size_t i = 0; i < weights.size(); ++i)
            if (weights[i] != 0) terms.push_back(a.mul({a.exact(weights[i]), directions[i]}));
        const Id repaired = a.add(std::move(terms));
        if (repaired == root) return {};
        report.rank = system.rank();
        report.candidates = directions.size();
        return amp_expression(a, repaired, masses_);
    };
    try {
        if (auto repaired = fit()) return repaired;
        const auto previous = directions.size();
        for (const auto target : targets) add(target);
        if (directions.size() > previous) return fit();
    } catch (const residue_unsupported&) {}
    return {};
}
} // namespace hepcat
