#include "amplitude.hpp"
#include "generation_current.hpp"
#include "continuations.hpp"
#include "validation_inventory.hpp"
#include "generation_plan.hpp"
#include "generation_sew.hpp"
#include "generation_spin.hpp"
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

// For two external null legs, <ij>[ij] = -s_ij. Write the chosen external
// spinor frame with that physical invariant in its denominators if requested.
Id physical_null_pair(Algebra& a, Id root, int i, int j) {
    const Id h = a.atom("\"Helicity\""), ang = a.atom("\"Angle\""), sq = a.atom("\"Square\"");
    const Id prop = a.call("PropDen",{a.call("Mom",{a.call("Multiparticle",{a.integer(i),a.integer(j)})}),a.integer(0)});
    std::map<Id,Id> memo;
    auto rewrite = [&](auto& self, Id value) -> Id {
        auto found = memo.find(value);
        if (found != memo.end()) return found->second;
        const auto& node = a.node(value);
        mpq_class n;
        if (node.head == "Power" && a.number(node.args[1],n) && n < 0 && n.get_den() == 1) {
            const auto& b = a.node(node.args[0]);
            if (b.head == "Times") {
                std::vector<Id> factors;
                for (Id part : b.args) factors.push_back(self(self,a.pow(part,n.get_num().get_si())));
                return memo[value] = a.mul(std::move(factors));
            }
            if (b.head == "SpinorChain" && b.args.size() == 2) {
                const auto& l = a.node(b.args[0]); const auto& r = a.node(b.args[1]);
                if (l.head == "Spinor" && r.head == "Spinor" && l.args.size() == 3 && r.args.size() == 3 &&
                    l.args[0] == h && r.args[0] == h && l.args[1] == r.args[1] &&
                    (l.args[1] == ang || l.args[1] == sq) &&
                    ((a.leg(l.args[2]) == i && a.leg(r.args[2]) == j) ||
                     (a.leg(l.args[2]) == j && a.leg(r.args[2]) == i))) {
                    auto other = l.args[1] == ang ? sq : ang;
                    auto conjugate = a.call("SpinorChain",{a.call("Spinor",{h,other,l.args[2]}),
                                                          a.call("Spinor",{h,other,r.args[2]})});
                    return memo[value] = a.pow(a.mul({a.integer(-1),conjugate,a.pow(prop,-1)}),-n.get_num().get_si());
                }
            }
        }
        if (!node.compound || node.head == "ModelParameter") return value;
        std::vector<Id> args;
        for (auto c : node.args) args.push_back(self(self,c));
        return memo[value] = a.call(node.head,std::move(args));
    };
    return rewrite(rewrite,root);
}

struct block_cut {
    std::vector<std::size_t> channels, trees;
    std::set<std::string> channel_species, tree_species;
    bool complete = true, null_vector = false;
    int spin2 = 0;
    bool competes = false;
    double work_per_tree = 0;
};

// An explicit momentum of the leg being continued can encode its four-point
// mass shell even when its two external spinors have the right spin weight.
bool explicit_cut_momentum(const Algebra& a, Id root, int slot) {
    std::unordered_map<Id,bool> memo;
    auto contains_label = [&](auto& self, Id id) -> bool {
        if (a.leg(id) == slot) return true;
        const auto& n = a.node(id);
        return n.head == "Multiparticle" && std::any_of(n.args.begin(),n.args.end(),
            [&](Id child) { return self(self,child); });
    };
    auto inspect = [&](auto& self, Id id) -> bool {
        if (auto it = memo.find(id); it != memo.end()) return it->second;
        const auto& n = a.node(id);
        bool used = false;
        if (n.head == "ModelLegOrbit") used = true;
        else if (n.head == "Mom" || n.head == "MomHat" || n.head == "MomQ" ||
                 n.head == "MomProd" || n.head == "Mandelstahm" || n.head == "Mass" ||
                 n.head == "xFactor" || n.head == "xTildeFactor")
            used = std::any_of(n.args.begin(),n.args.end(),[&](Id child){ return contains_label(contains_label,child); });
        else if (n.head == "SpinorChain" || n.head == "SpinorTrace" || n.head == "Plus" ||
                 n.head == "Times" || n.head == "Power" || n.head == "PropDen")
            used = std::any_of(n.args.begin(),n.args.end(),[&](Id child){ return self(self,child); });
        return memo.emplace(id,used).first->second;
    };
    return inspect(inspect,root);
}

// Only competing complete cuts affect the expression. For disjoint cuts the
// same blocks are sewn in either order, so skip even the estimates.
bool rank_competing_cuts(std::vector<block_cut*>& priority, std::size_t tree_count,
                         const model& m, const std::vector<generation::plan>& channels, bool currents_only) {
    if (priority.size() < 2) return false;
    if (currents_only) {
        // The common fast path keeps its existing order without estimating costs.
        std::size_t singleton_fermions = 0, vector_blocks = 0;
        for (const auto* cut : priority) {
            if (cut->spin2 == 1) {
                if (cut->trees.size() > 1) return false;
                ++singleton_fermions;
            } else if (cut->spin2 == 2 && cut->trees.size() > 1) ++vector_blocks;
        }
        if (singleton_fermions < tree_count || vector_blocks < 2) return false;
    }
    std::vector<block_cut*> owner(tree_count,nullptr);
    for (auto* cut : priority) {
        for (auto t : cut->trees) {
            if (owner[t]) cut->competes = owner[t]->competes = true;
            owner[t] = cut;
        }
    }
    std::vector<block_cut*> competing;
    std::map<std::pair<std::size_t,int>,double> widths;
    const auto& a = m.algebra();
    for (auto* cut : priority) {
        if (!cut->competes) continue;
        competing.push_back(cut);
        double work = 0;
        for (auto index : cut->channels) for (const auto& term : channels[index].terms) {
            double branches = std::max(1,cut->spin2), nodes = 0;
            for (const auto& vertex : term.vertices) {
                const auto& row = m.vertices()[vertex.row];
                const int slot = 1 + int(std::find(vertex.slots.begin(),vertex.slots.end(),-1) - vertex.slots.begin());
                if (cut->spin2) {
                    auto [it,fresh] = widths.try_emplace({vertex.row,slot},1.0);
                    if (fresh) it->second = generation::open_spin_terms(a,row.expression,slot) *
                                             generation::open_spin_terms(a,row.factor,slot);
                    branches *= it->second;
                }
                nodes += double(a.cost(row.expression)) + double(a.cost(row.factor));
            }
            work += branches * nodes;
        }
        cut->work_per_tree = work / double(cut->trees.size());
    }
    const auto previous = competing;
    std::stable_sort(competing.begin(),competing.end(),[](const auto* l,const auto* r) {
        return l->work_per_tree < r->work_per_tree;
    });
    if (competing == previous) return false;
    // Keep canonical order if another traversal selects exactly the same blocks.
    auto selects = [&](const auto& order) {
        std::vector<bool> taken(tree_count);
        std::set<const block_cut*> selected;
        for (auto* cut : order) {
            if (std::any_of(cut->trees.begin(),cut->trees.end(),[&](auto i){ return taken[i]; })) continue;
            selected.insert(cut);
            for (auto i : cut->trees) taken[i] = true;
        }
        return selected;
    };
    const auto old_cover = selects(previous), new_cover = selects(competing);
    if (old_cover == new_cover) return false;
    if (currents_only) {
        // Prefer two or more complete currents of the same massive species
        // when they replace *all* individual fermion attachments. Retain the
        // usual order if any packed block explicitly uses the cut momentum.
        if (old_cover.size() != tree_count || new_cover.size() < 2) return false;
        for (const auto* cut : old_cover)
            if (cut->spin2 != 1 || cut->trees.size() != 1) return false;
        std::string species;
        std::size_t covered = 0;
        for (const auto* cut : new_cover) {
            if (cut->spin2 != 2 || cut->trees.size() < 2) return false;
            covered += cut->trees.size();
            for (auto index : cut->channels) for (const auto& term : channels[index].terms) {
                const auto& edge = term.edges.front();
                const auto& particle = std::min(edge.particle_a,edge.particle_b);
                if (species.empty()) species = particle;
                if (species != particle) return false;
                for (const auto& v : term.vertices) {
                    const auto open = std::find(v.slots.begin(),v.slots.end(),-1);
                    if (open == v.slots.end()) return false;
                    const int slot = 1 + static_cast<int>(open-v.slots.begin());
                    const auto& row = m.vertices()[v.row];
                    if (explicit_cut_momentum(a,row.expression,slot) ||
                        explicit_cut_momentum(a,row.factor,slot)) return false;
                }
            }
        }
        if (covered != tree_count) return false;
    }
    auto next = competing.begin();
    for (auto*& cut : priority) if (cut->competes) cut = *next++;
    return true;
}
} // namespace

// A balanced massless-vector exchange joins two complete lower amplitudes.
// A corner made entirely of gauge bosons is particularly expensive to open.
// Prefer one coherent shift across such a cut, preserving its color sum.
amplitude::null_block_plan amplitude::plan_null_blocks(const std::vector<generation::plan>& plans) const {
    const auto& lower = *channels_model_;
    const auto& legs = particles_;
    null_block_plan out;
    const auto n = legs.size();
    if (n < 6 || references_ == generation_references::keep) return out;
    std::vector<int> negative, positive;
    std::vector<bool> vectors(n);
    for (std::size_t k = 0; k < n; ++k) {
        const auto& p = lower.particle(legs[k]);
        vectors[k] = p.spin2 == 2 && p.mass == "0";
        if (!vectors[k] || legs[k].size() < 3) continue;
        const auto suffix = legs[k].substr(legs[k].size()-2);
        if (suffix == ".-") negative.push_back(k+1);
        if (suffix == ".+") positive.push_back(k+1);
    }
    std::vector<const std::vector<int>*> cuts;
    for (const auto& plan : plans) {
        if (plan.terms.empty()) continue;
        const auto& edge = plan.terms.front().edges.front();
        if (std::min(edge.legs.size(), n-edge.legs.size()) != n/2) continue;
        const auto& p = lower.particle(edge.particle_a);
        if (p.spin2 != 2 || p.mass != "0") {
            out.other_blocks = true;
            continue;
        }
        out.available = true;
        bool left = true, right = true;
        for (std::size_t k = 0; k < n; ++k) {
            if (vectors[k]) continue;
            if (std::find(edge.legs.begin(),edge.legs.end(),int(k+1)) != edge.legs.end()) left = false;
            else right = false;
        }
        out.vector_corner |= left || right;
        cuts.push_back(&edge.legs);
    }
    // A helicity sector need not have a nonzero balanced cut. A
    // three-point corner also supports the common shift when every leg
    // is a massless vector. Keep balanced cuts first when both exist.
    if (cuts.empty() && std::all_of(vectors.begin(),vectors.end(),[](bool v) { return v; })) {
        for (const auto& plan : plans) {
            if (plan.terms.empty() || plan.terms.front().edges.empty()) continue;
            const auto& edge = plan.terms.front().edges.front();
            const auto& p = lower.particle(edge.particle_a);
            if (p.spin2 != 2 || p.mass != "0") continue;
            cuts.push_back(&edge.legs);
        }
        out.vector_corner = !cuts.empty();
    }
    for (int i : negative) for (int j : positive) {
        for (const auto* side : cuts) {
            auto contains = [&](int k) { return std::find(side->begin(),side->end(),k) != side->end(); };
            if (contains(i) == contains(j)) continue;
            out.square = i;
            out.angle = j;
            return out;
        }
    }
    return out;
}

// Keep the full signed lower products (including preparation remainders).
// A single shift acts on all colors, helicities and moving poles together.
// The caller checks the result against the untouched inventory, including
// every stationary channel and every model-zero residue.
std::optional<amplitude::sewn_contour> amplitude::sew_vector_contour(
        const null_block_plan& shift, const std::vector<generation::plan>& plans) const {
    Algebra a;
    amp_expression zero("0",masses_);
    a.setKinematics(zero.import_masses(a),{});
    const auto inventory = validation_detail::validation_inventory(a,*this,zero,false);
    std::vector<std::pair<numerator_shell,Id>> sources;
    for (const auto& cut : inventory.channels)
        if (cut.supplied && cut.target != a.integer(0)) sources.emplace_back(cut.shell,cut.target);
    auto sum = [&]() -> std::optional<sewn_contour> {
        auto terms = complete_null_contour(a,sources,shift.square,shift.angle);
        const auto count = terms.size();
        if (!count) return {};
        return sewn_contour{amp_expression(a,a.add(std::move(terms)),masses_),count,false};
    };
    auto raw = sum();
    if (!raw || plans.empty() || particles_.size() != 6 || !shift.vector_corner) return raw;

    // Four-point identities can remove inverse internal brackets before
    // contraction. A shell's target includes *all* species of the same
    // mass. Never replace it with one member of a degenerate exchange.
    const auto& lower = *channels_model_;
    bool changed = false;
    for (auto& source : sources) {
        const auto& side = source.first.legs;
        auto has = [&](int k) { return std::find(side.begin(),side.end(),k) != side.end(); };
        if (source.first.mass != "0" || side.size() != 3 || has(shift.square) == has(shift.angle)) continue;
        const generation::plan* match = nullptr;
        for (const auto& plan : plans) {
            if (plan.terms.empty()) continue;
            const auto& edge = plan.terms.front().edges.front();
            if (edge.legs != side || lower.particle(edge.particle_a).mass != "0") continue;
            if (match) { match = nullptr; break; }
            match = &plan;
        }
        if (!match || lower.particle(match->terms.front().edges.front().particle_a).spin2 != 2) continue;
        try {
            Algebra tree(&lower.algebra());
            tree.setKinematics(zero.import_masses(tree),{});
            const Id root = generation::sew(tree,lower,particles_,*match,false,true,
                                             references_ == generation_references::physical,true,true);
            const Id alternative = amp_expression(tree,root,masses_).import_into(a);
            if (alternative == a.integer(0) || a.cost(alternative) >= a.cost(source.second)) continue;
            // Compare just the changed contribution, after the shift. The
            // full sum may be far beyond the polynomial expansion budget.
            const auto original = complete_null_contour(a,{source},shift.square,shift.angle);
            const auto reduced = complete_null_contour(a,{{source.first,alternative}},shift.square,shift.angle);
            if (original.size() != 1 || reduced.size() != 1 || a.cost(reduced[0]) >= a.cost(original[0])) continue;
            if (reported_expression_complexity(a,reduced[0]) > reported_expression_complexity(a,original[0])) continue;
            source.second = alternative;
            changed = true;
        } catch (const std::length_error&) {
            // An optional size comparison cannot disqualify the raw product.
        } catch (const std::overflow_error&) {
            // The original product remains available even for huge scores.
        } catch (const std::invalid_argument&) {
            // A lower expression can be rational in the intermediate spinors.
        } catch (const residue_unsupported&) {
            // Its original on-shell product is still usable on the contour.
        }
    }
    if (changed) {
        auto shorter = sum();
        if (shorter && shorter->products == raw->products &&
            shorter->expression.leaf_count() < raw->expression.leaf_count()) {
            shorter->compact = true;
            return shorter;
        }
    }
    return raw;
}

// Partition the model's tree topologies before forming spin polynomials. A
// complete pair of lower amplitudes already sums the trees on both sides of
// its cut. Use that product once, substitute nothing on intersecting groups,
// and retain all elementary trees left over, including local vertices and
// junctions with no internal fermion. This does not assume an Abelian theory.
std::optional<amp_expression> amplitude::sew_model_trees(std::vector<generation::plan> channels, construction_report& report,
                                                         bool mutual_vectors, std::vector<amplitude_item>* individual_poles,
                                                         block_order order, sewing_selection& selection) const {
    const model& vertices = *vertices_model_;
    const model& lower = *channels_model_;
    const auto n = particles_.size();
    selection = {};
    std::vector<int> light;
    if (mutual_vectors) {
        for (std::size_t k = 0; k < n; ++k)
            if (vertices.particle(particles_[k]).mass == "0") light.push_back(k+1);
        if (light.size() != 2 || references_ == generation_references::keep) return {};
        const auto& l = particles_[light[0]-1];
        const auto& r = particles_[light[1]-1];
        auto helicity_vector = [&](const std::string& v) {
            return vertices.particle(v).spin2 == 2 && v.size() >= 2 &&
                (v.substr(v.size()-2) == ".+" || v.substr(v.size()-2) == ".-");
        };
        if (!helicity_vector(l) || !helicity_vector(r)) return {};
    }
    // Signed residue generation has consumed every channel. Drop plans that
    // cannot replace a block before allocating the elementary tree inventory.
    channels.erase(std::remove_if(channels.begin(), channels.end(), [&](const auto& plan) {
        if (plan.terms.empty()) return true;
        const auto& edge = plan.terms.front().edges.front();
        const auto count = edge.legs.size();
        if (std::min(count, n - count) != n / 2) return true;
        const auto& p = lower.particle(edge.particle_a);
        // A three-point null corner has separate complex branches. Only
        // combine two complete amplitudes with at least four legs each.
        return p.mass == "0" && p.spin2 == 2 &&
            (n < 6 || order != block_order::with_null_vectors || references_ == generation_references::keep);
    }), channels.end());
    amp_expression sum("0", masses_);
    Algebra& destination = *sum.arena_;
    destination.setKinematics(sum.import_masses(destination), {});
    std::map<std::size_t,Id> contracted_junctions;
    std::vector<generation::plan> trees;
    for (auto& plan : generation::spinor_tree_plans(vertices, particles_)) {
        // The six helicity assignments of a fully internal minimal Yang-Mills
        // vertex can present different slot orders of the same antisymmetric
        // color tensor. Contract the complete set before splitting color rows.
        if (plan.terms.size() == 6 && references_ == generation_references::physical) {
            Algebra scratch(&vertices.algebra());
            scratch.setKinematics(sum.import_masses(scratch), {});
            if (auto root = generation::sew_vector_junction(scratch,vertices,particles_,plan)) {
                contracted_junctions.emplace(trees.size(),amp_expression(scratch,*root,masses_).import_into(destination));
                trees.push_back(std::move(plan));
                continue;
            }
        }
        std::vector<generation::plan> assignment;
        assignment.push_back(std::move(plan));
        generation::resolve_diagram_colors(assignment,vertices,particles_);
        for (auto& colored : assignment) trees.push_back(std::move(colored));
    }
    if (mutual_vectors) {
        // The opposite-helicity dyads coincide, so the minimal cubic current
        // vanishes in their mutual reference frame. For equal helicities the
        // remaining momentum difference is contracted during spin sewing.
        const bool opposite = particles_[light[0]-1].back() != particles_[light[1]-1].back();
        bool found = false;
        for (auto& plan : trees) {
            const auto zero = std::remove_if(plan.terms.begin(),plan.terms.end(),[&](const auto& term) {
                const bool minimal = std::any_of(term.vertices.begin(),term.vertices.end(),[&](const auto& v) {
                    return bool(generation::minimal_vector_corner(vertices,v,light));
                });
                found |= minimal;
                return minimal && opposite;
            });
            plan.terms.erase(zero,plan.terms.end());
        }
        if (!found) return {};
    }
    std::map<cut_key, block_cut> groups;
    if (!mutual_vectors && !channels.empty()) {
        for (std::size_t i = 0; i < channels.size(); ++i) {
            const auto& terms = channels[i].terms;
            const auto& edge = terms.front().edges.front();
            const auto key = cut_of(edge, n);
            const auto& particle = lower.particle(edge.particle_a);
            if (!std::all_of(terms.begin(), terms.end(), [&](const auto& t) {
                    return cut_of(t.edges.front(), n) == key;
                })) continue;
            auto& group = groups[key];
            group.spin2 = particle.spin2;
            group.null_vector = particle.mass == "0" && particle.spin2 == 2;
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

    std::vector<block_cut*> priority;
    for (auto& [key, group] : groups) {
        if (!group.complete || group.trees.empty()) continue;
        // The lower model omits identically zero helicity amplitudes.
        // A null cut can therefore have one surviving product even when
        // elementary trees exist for both polarizations. Group the entire
        // cut once. A cut with no product never enters this inventory.
        if (group.null_vector) {
            if (!std::includes(group.tree_species.begin(),group.tree_species.end(),
                               group.channel_species.begin(),group.channel_species.end())) continue;
        } else if (group.channel_species != group.tree_species) continue;
        priority.push_back(&group);
    }
    std::stable_sort(priority.begin(), priority.end(), [](const auto* l, const auto* r) {
        // A sewn Dirac or Weyl index is linear. Other things equal, contract
        // that index before opening a vector polarization. Prefer larger
        // savings in complete tree evaluations within each class.
        if ((l->spin2 == 1) != (r->spin2 == 1)) return l->spin2 == 1;
        return l->trees.size() > r->trees.size();
    });

    selection.changed_cover = order != block_order::coverage && n % 2 &&
        rank_competing_cuts(priority,trees.size(),lower,channels,order != block_order::alternative);
    if (order == block_order::alternative && !selection.changed_cover) return {};

    std::vector<Id> terms;
    std::vector<bool> covered(trees.size());
    const bool refs = references_ != generation_references::keep;
    const bool physical = !mutual_vectors && references_ == generation_references::physical;
    auto sew = [&](const model& source, const generation::plan& plan) {
        // Release temporary contractions for each tree. Only the final
        // spinor word is interned in the shared output arena.
        Algebra scratch(&source.algebra());
        scratch.setKinematics(sum.import_masses(scratch), {});
        const Id root = generation::sew(scratch, source, particles_, plan, false, refs, physical, true, true, mutual_vectors);
        return amp_expression(scratch, root, masses_).import_into(destination);
    };

    report.sewing_block_products = report.sewing_elementary_trees = 0;
    if (individual_poles) individual_poles->clear();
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
        if (group->null_vector) {
            selection.null_products += products.size();
            selection.null_trees += group->trees.size();
        }
    }
    for (std::size_t i = 0; i < trees.size(); ++i) {
        if (covered[i] || trees[i].terms.empty()) continue;
        const auto junction = contracted_junctions.find(i);
        const Id term = junction == contracted_junctions.end() ? sew(vertices, trees[i]) : junction->second;
        terms.push_back(term);
        if (individual_poles && !report.sewing_block_products) {
            // Each root shares the output arena. Its explicit pole inventory lets
            // the local numerator fit exclude trees already present in a full cut.
            std::vector<numerator_shell> shells;
            for (const auto& edge : trees[i].terms.front().edges)
                shells.push_back({cut_of(edge,n).first, vertices.particle(edge.particle_a).mass});
            amplitude_item item("0",masses_,std::move(shells));
            item.expression = sum;
            item.expression.root_ = term;
            item.reduced_ = true;
            individual_poles->push_back(std::move(item));
        }
        ++report.sewing_elementary_trees;
    }
    Id root = destination.add(std::move(terms));
    if (mutual_vectors && references_ == generation_references::physical)
        root = physical_null_pair(destination,root,light[0],light[1]);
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
    // Bound the optional proposal. The caller retains its outstanding check
    // if this low-dimensional family cannot represent the missing remainder.
    constexpr std::size_t max_directions = 96;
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
    // A lower amplitude can acquire a regular term when continued away from
    // one of its own poles. In the parent this changes an exchange residue.
    // Try the complete exchange trees containing each model contact before
    // separating the spinor monomials. Crossings of the same vertices must
    // share a coefficient. A local vertex of the target itself is never varied.
    auto vector_cubic = [&](const model_vertex& row) {
        return row.legs.size() == 3 && std::all_of(row.legs.begin(), row.legs.end(), [&](const auto& name) {
            const auto& p = vertices_model_->particle(name);
            return p.spin2 == 2 && p.color == 1;
        });
    };
    const auto& rows = vertices_model_->vertices();
    if (particles_.size() >= 5 && std::any_of(rows.begin(), rows.end(), [&](const auto& row) {
            return row.legs.size() >= 4 || vector_cubic(row);
        })) {
        auto trees = generation::spinor_tree_plans(*vertices_model_, particles_);
        generation::resolve_diagram_colors(trees, *vertices_model_, particles_);
        std::map<std::vector<std::size_t>, std::vector<const generation::plan*>> contact_trees;
        auto contact_rows = [](const generation::term& term) {
            std::vector<std::size_t> rows;
            if (!term.edges.empty())
                for (const auto& vertex : term.vertices)
                    if (vertex.slots.size() >= 4) rows.push_back(vertex.row);
            std::sort(rows.begin(), rows.end());
            return rows;
        };
        std::size_t count = 0;
        for (const auto& tree : trees) {
            if (tree.terms.empty()) continue;
            auto contacts = contact_rows(tree.terms.front());
            if (contacts.empty() || !std::all_of(tree.terms.begin() + 1, tree.terms.end(),
                    [&](const auto& term) { return contact_rows(term) == contacts; })) continue;
            count += tree.terms.size();
            if (count > max_directions) break;
            contact_trees[std::move(contacts)].push_back(&tree);
        }
        if (count <= max_directions) try {
            for (const auto& group : contact_trees) {
                std::vector<Id> terms;
                for (const auto* tree : group.second) {
                    Algebra scratch(&vertices_model_->algebra());
                    scratch.setKinematics(seed.import_masses(scratch), {});
                    const Id term = generation::sew(scratch, *vertices_model_, particles_, *tree, false,
                        references_ != generation_references::keep, references_ == generation_references::physical,
                        true, true);
                    terms.push_back(amp_expression(scratch, term, masses_).import_into(a));
                }
                const auto direction = a.add(std::move(terms));
                if (direction != zero && seen.insert(direction).second) directions.push_back(direction);
            }
            if (auto repaired = fit()) return repaired;
        } catch (const std::invalid_argument&) {
            // The lower contact is rational in its internal little-group spinors.
        } catch (const residue_unsupported&) {}
        // Two vector cubics can stand for a complete lower amplitude
        // only up to a local term. Its coefficients need not be present
        // in the elementary model. Fit them from the *parent* cuts, with
        // the actual couplings, color tensors and signed fermion crossings.
        const auto previous = directions.size();
        for (const auto& tree : trees) {
            if (tree.terms.empty()) continue;
            const auto& vertices = tree.terms.front().vertices;
            if (std::count_if(vertices.begin(), vertices.end(), [&](const auto& v) {
                    return vector_cubic(rows[v.row]);
                }) < 2) continue;
            try {
                Algebra scratch(&vertices_model_->algebra());
                scratch.setKinematics(seed.import_masses(scratch), {});
                for (Id id : generation::vector_contact_basis(scratch, *vertices_model_, particles_, tree,
                        references_ != generation_references::keep, references_ == generation_references::physical)) {
                    const auto term = amp_expression(scratch, id, masses_).import_into(a);
                    if (term != zero && seen.insert(term).second) directions.push_back(term);
                }
            } catch (const std::invalid_argument&) {
                // A nonminimal or rational vertex may have no polynomial current.
            } catch (const residue_unsupported&) {}
            if (directions.size() > max_directions) break;
        }
        if (directions.size() > previous && directions.size() <= max_directions) try {
            if (auto repaired = fit()) {
                report.route += "+VectorContact";
                return repaired;
            }
        } catch (const residue_unsupported&) {}
        directions.clear();
        seen.clear();
    }
    if (a.node(root).head == "Plus") {
        for (Id term : a.node(root).args) add(term);
    } else add(root);
    if (directions.size() > max_directions) return {};
    try {
        if (auto repaired = fit()) return repaired;
        const auto previous = directions.size();
        for (const auto target : targets) add(target);
        if (directions.size() > previous) return fit();
    } catch (const residue_unsupported&) {}
    return {};
}
} // namespace hepcat
