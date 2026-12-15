#include "sewing_reuse.hpp"
#include "generation_spin.hpp"
#include "validation_color_polynomial.hpp"

#include <algorithm>
#include <array>
#include <map>
#include <unordered_set>

namespace hepcat::generation {
namespace {
using ids = std::vector<Id>;
// Which ends of this particular spin sum occur in the expression?
// A momentum insertion alone does not depend on the internal spin.
struct dependence {
    Algebra& a;
    Id momentum, upper;
    std::unordered_map<Id, unsigned> memo;
    unsigned operator()(Id x) {
        if (auto it = memo.find(x); it != memo.end())
            return it->second;
        const auto& n = a.node(x);
        unsigned mask = 0;
        if (n.head == "Spinor" && n.args.size() == 5 && n.args[3] == momentum)
            mask = n.args[1] == upper ? 1u : 2u;
        else
            for (Id i : n.args)
                mask |= (*this)(i);
        return memo.emplace(x, mask).first->second;
    }
};

struct pair_term {
    Id left, right, weight;
};

// Collect a sum by the exact product carrying the open spin. For a vector
// this can be a pair of chains, a squared chain or an unexpanded product
// with another open sum. For example, (x AB + y AB + z CD)(E+F) needs
// only four projections once x and y have been combined. Only descend into
// a nested sum when every other factor is independent of this spin.
Id collect_open(Algebra& a, dependence& depends, Id root, sewing_reuse_report& report) {
    std::map<ids, ids> coefficients;
    std::size_t terms = 0;
    auto visit = [&](auto& self, Id id, Id weight) -> bool {
        const auto& n = a.node(id);
        if (n.head == "Plus") {
            for (auto term : n.args)
                if (!self(self, term, weight))
                    return false;
            return true;
        }
        ids active;
        if (n.head == "Times") {
            ids scalar{weight};
            for (Id f : n.args)
                (depends(f) ? active : scalar).push_back(f);
            if (active.empty())
                return false;
            weight = a.mul(std::move(scalar));
            if (active.size() == 1 && a.node(active.front()).head == "Plus")
                return self(self, active.front(), weight);
        } else if (depends(id))
            active.push_back(id);
        else
            return false;
        if (++terms > 1024)
            return false;
        coefficients[std::move(active)].push_back(weight);
        return true;
    };
    if (!visit(visit, root, a.integer(1)) || terms == coefficients.size())
        return root;
    ids result;
    for (auto& [open, weights] : coefficients) {
        Id coefficient = a.factorSum(a.add(std::move(weights)));
        result.push_back(a.mul({a.mul(open), coefficient}));
    }
    Id reduced = a.add(std::move(result));
    if (a.cost(reduced) >= a.cost(root))
        return root;
    report.collected_spin_terms += terms - coefficients.size();
    return reduced;
}

// A*B + A*C = A*(B+C). Match the complete common side, including
// the orientation of every spinor. Never infer a missing permutation.
// Apply to both sides in turn, so a rectangle of orderings can become
// (A+B)*(C+D), but only if all four products were actually present.
void collect_side(Algebra& a, std::vector<pair_term>& terms, sewing_reuse_report& report) {
    std::map<Id, ids> grouped;
    for (const auto& term : terms)
        grouped[term.left].push_back(a.mul({term.weight, term.right}));
    terms.clear();
    for (auto& [fixed, parts] : grouped) {
        if (parts.size() > 1)
            report.grouped_summands += parts.size() - 1;
        Id sum = parts.size() == 1 ? parts.front() : a.factorSum(a.add(std::move(parts)));
        if (sum != a.integer(0))
            terms.push_back({sum, fixed, a.integer(1)});
    }
}
} // namespace

bool sewing_batch::needs_frame(Id id) {
    if (auto it = deferred.find(id); it != deferred.end())
        return it->second;
    const auto& n = a.node(id);
    const bool found =
        n.head == "ConstructiveDiagrams`xFactor" || n.head == "ConstructiveDiagrams`xTildeFactor" ||
        n.head == "xFactor" || n.head == "xTildeFactor" ||
        std::any_of(n.args.begin(), n.args.end(), [&](Id child) { return needs_frame(child); });
    return deferred.emplace(id, found).first->second;
}

bool sewing_batch::collect(Id expression, cuts pending) {
    if (pending.empty() || needs_frame(expression))
        return false;
    // Grow the smaller branches first. The two orientations of a balanced
    // cut use the same canonical label from generation_sew.
    // Projectors on several vector lines can be much larger if their
    // order changes. Preserve the planner's order for higher spins.
    if (std::all_of(pending.begin(), pending.end(), [](const auto& c) { return c.rank == 1; }))
        std::sort(pending.rbegin(), pending.rend());
    else
        std::reverse(pending.begin(), pending.end());
    if (expression != a.integer(0))
        rows.push_back({expression, std::move(pending)});
    return true;
}

void sewing_batch::eliminate(const spin_cut& cut, std::vector<product> inputs) {
    dependence depends{a, cut.momentum, a.atom("\"Upper\""), {}};
    std::map<std::pair<cuts, Id>, std::vector<pair_term>> groups;
    std::unordered_map<Id, Id> cache;
    std::unordered_map<Id, ids> projections;
    std::unordered_map<Id, Id> collected;
    vector_projection_cache partial{a, cut.momentum, cut.mass, cut.denominator, {}};
    auto project = [&](Id active) {
        return inputs.size() == 1 ? sew_vector_terms(a, active, cut.momentum, cut.mass, cut.denominator)
                                  : partial.project(active);
    };
    validation_detail::color_polynomial color(a);
    const Id zero = a.integer(0);
    auto close = [&](Id active, Id spectators, cuts remaining) {
        if (active == zero)
            return;
        // A previous vector projection may have carried the two ends
        // of this cut, plus spectators, into the same sum. Collect by
        // the complete open product before distributing either end.
        // Keep short sums intact so the tensor exporter can still
        // exploit independent external spin slots in their coefficients.
        if (collect_both_ends && cut.rank == 2 && a.cost(active) >= 4096 && a.node(active).head == "Plus" &&
            a.node(active).args.size() >= 8 && a.node(active).args.size() <= 1024) {
            auto [it, fresh] = collected.try_emplace(active, active);
            if (fresh)
                it->second = collect_open(a, depends, active, report);
            active = it->second;
            if (active == zero)
                return;
        }
        if (cut.rank == 2 && separate_projections) {
            auto [it, fresh] = projections.try_emplace(active);
            if (fresh) {
                ++report.distinct_contractions;
                it->second = project(active);
            } else
                ++report.reused_contractions;
            ids weighted;
            weighted.reserve(it->second.size());
            for (Id term : it->second)
                weighted.push_back(a.mul({term, spectators}));
            Id sum = a.add(std::move(weighted));
            if (sum != zero)
                rows.push_back({sum, std::move(remaining)});
            return;
        }
        auto [it, fresh] = cache.emplace(active, zero);
        if (fresh) {
            ++report.distinct_contractions;
            it->second = cut.rank == 2
                             ? a.add(project(active))
                             : sew_spin(a, active, cut.momentum, cut.mass, cut.rank);
        } else
            ++report.reused_contractions;
        if (it->second != zero)
            rows.push_back({a.mul({spectators, it->second}), std::move(remaining)});
    };

    for (auto& row : inputs) {
        std::array<ids, 4> pieces;
        ids scalars;
        auto split = [&](Id factor) {
            const auto& n = a.node(factor);
            // Keep the exact spectator spin and color factors outside a
            // vector projection. Scalar propagators from either subtree
            // can accompany their own term in the shared current. Only
            // on the final fermion cut can we absorb all colorless factors.
            const auto mask = depends(factor);
            if (!mask && cut.rank <= 2 &&
                ((n.head == "Power" && a.node(n.args.front()).head == "PropDen") ||
                 (cut.rank == 1 && row.pending.empty() && !color.contains_color(factor))))
                scalars.push_back(factor);
            else
                pieces[mask].push_back(factor);
        };
        const auto& n = a.node(row.expression);
        if (n.head == "Times")
            for (Id f : n.args)
                split(f);
        else
            split(row.expression);
        Id outside = a.mul(std::move(pieces[0]));
        if (!pieces[3].empty() || pieces[1].empty() || pieces[2].empty()) {
            // An already connected pair of endpoints, e.g. a spin trace.
            for (int i : {1, 2})
                pieces[3].insert(pieces[3].end(), pieces[i].begin(), pieces[i].end());
            scalars.push_back(outside);
            close(a.mul(std::move(pieces[3])), a.mul(std::move(scalars)), std::move(row.pending));
            continue;
        }
        groups[{std::move(row.pending), outside}].push_back(
            {a.mul(std::move(pieces[1])), a.mul(std::move(pieces[2])), a.mul(std::move(scalars))});
    }
    for (auto& [key, terms] : groups) {
        if (cut.rank <= 2 && terms.size() > 1) {
            // The first pass puts each propagator weight on the varying
            // side. Choose the most repeated vector current as the fixed
            // side first, independent of which endpoint was raised.
            if (cut.rank == 2) {
                std::unordered_set<Id> left, right;
                for (const auto& t : terms) {
                    left.insert(t.left);
                    right.insert(t.right);
                }
                if (right.size() < left.size())
                    for (auto& t : terms)
                        std::swap(t.left, t.right);
            }
            collect_side(a, terms, report);
            collect_side(a, terms, report);
        }
        for (const auto& t : terms) {
            ids active, outside{key.second, t.weight};
            auto split = [&](Id item) {
                if (!depends(item))
                    outside.push_back(item);
                else if (cut.rank <= 2 && a.node(item).head == "Plus") {
                    auto [it, fresh] = collected.try_emplace(item, item);
                    if (fresh)
                        it->second = collect_open(a, depends, item, report);
                    active.push_back(it->second);
                } else
                    active.push_back(item);
            };
            for (Id id : {t.left, t.right}) {
                const auto& n = a.node(id);
                if (n.head == "Times")
                    for (Id f : n.args)
                        split(f);
                else
                    split(id);
            }
            close(a.mul(std::move(active)), a.mul(std::move(outside)), key.first);
        }
    }
    report.reused_projectors += partial.hits;
}

Id sewing_batch::finish() {
    ids result;
    // Process all products ready for the same cut together. Each step
    // removes exactly one pending cut from the corresponding products.
    std::map<spin_cut, std::vector<product>> pending;
    for (;;) {
        for (auto& row : rows) {
            if (row.pending.empty())
                result.push_back(row.expression);
            else {
                const auto cut = row.pending.back();
                row.pending.pop_back();
                pending[cut].push_back(std::move(row));
            }
        }
        rows.clear();
        if (pending.empty())
            break;
        auto batch = pending.extract(pending.begin());
        eliminate(batch.key(), std::move(batch.mapped()));
    }
    return a.add(std::move(result));
}
} // namespace hepcat::generation
