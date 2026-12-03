#include "ordered_retained.hpp"
#include "modular_fit.hpp"
#include <algorithm>
#include <limits>
#include <tuple>

namespace hepcat {
// Explicit inverse masses can amplify cancellations in a regular light-mass limit.
// A mass in a physical propagator is part of the pole and is allowed.
bool has_inverse_mass(const Algebra &a, Id root, Id mass) {
    std::set<Id> visited;
    auto visit = [&](auto self, Id id) -> bool {
        if (!visited.insert(id).second) return false;
        const auto &node = a.node(id);
        if (node.head == "Power" && node.args.size() == 2) {
            mpq_class power;
            const auto &base = a.node(node.args[0]);
            if ((node.args[0] == mass || (base.head == "Times" &&
                 std::find(base.args.begin(), base.args.end(), mass) != base.args.end())) &&
                a.number(node.args[1], power) && power < 0) return true;
        }
        return std::any_of(node.args.begin(), node.args.end(), [&](Id sub) { return self(self, sub); });
    };
    return visit(visit, root);
}

namespace {
using namespace pole_fit;
// A conservative upper bound on the shifted numerator degree. Only physical
// propagators with the quadratic-shift witness may subtract two powers.
struct structure {
    int degree = 0;
    std::set<Id> poles;
};
// Multiplicities of external angle and square brackets present in every
// term. A sum takes the intersection, so factored inputs need no expansion.
using bracket_powers = std::map<Id, unsigned>;

void intersect_brackets(bracket_powers &left, const bracket_powers &right) {
    for (auto it = left.begin(); it != left.end();) {
        auto found = right.find(it->first);
        if (found == right.end()) it = left.erase(it);
        else {
            it->second = std::min(it->second, found->second);
            ++it;
        }
    }
}

bracket_powers common_brackets(const Algebra &a, Id root) {
    const auto &node = a.node(root);
    if (node.head == "SpinorChain" && node.args.size() == 2) {
        for (Id ep : node.args) {
            const auto &spinor = a.node(ep);
            if (spinor.head != "Spinor" || spinor.args.size() != 3) return {};
            const int leg = a.leg(spinor.args[2]);
            if (leg < 1 || leg > static_cast<int>(a.masses().size())) return {};
            const auto &kind = a.node(spinor.args[0]).head;
            if (kind != "\"Spin\"" && kind != "\"Helicity\"") return {};
        }
        return {{root, 1}};
    }
    bracket_powers result;
    if (node.head == "Power") {
        mpq_class exponent;
        if (a.number(node.args[1], exponent) && exponent.get_den() == 1 && exponent > 0 && exponent <= 4) {
            result = common_brackets(a, node.args[0]);
            for (auto &entry : result) entry.second *= exponent.get_num().get_ui();
        }
    } else if (node.head == "Times") {
        for (Id term : node.args)
            for (auto [id, power] : common_brackets(a, term)) result[id] += power;
    } else if (node.head == "Plus" && !node.args.empty()) {
        result = common_brackets(a, node.args.front());
        for (std::size_t i = 1; i < node.args.size() && !result.empty(); ++i)
            intersect_brackets(result, common_brackets(a, node.args[i]));
    }
    return result;
}

// One color coefficient can have fewer nonzero poles than the full amplitude.
// The shared brackets already supply some external spin slots on every cut.
struct shared_bracket_basis {
    ids poles;
    std::vector<int> free_spins;
    Id factor{};
    std::set<std::tuple<Id, int, int>> generated;
    std::map<int, std::vector<tensor>> numerators;
    std::size_t visits = 0;

    bool initialize(Algebra &a, const std::vector<cut> &cuts, const std::vector<int> &spins,
                    const std::vector<int> *fixed_weights = nullptr) {
        free_spins = spins;
        bracket_powers shared;
        for (const auto &c : cuts) {
            if (c.target == a.integer(0)) continue;
            auto brackets = common_brackets(a, c.target);
            if (poles.empty()) shared = std::move(brackets);
            else intersect_brackets(shared, brackets);
            if (shared.empty()) return false;
            poles.push_back(c.propagator);
        }
        ids factors;
        for (auto [bracket, power] : shared) {
            if (fixed_weights) {
                const auto &ends = a.node(bracket).args;
                auto shifts = [&](Id ep) {
                    const auto &s = a.node(ep).args;
                    const int leg = a.leg(s[2]) - 1;
                    if (a.masses()[leg] != a.integer(0)) return false;
                    const bool angle = a.node(s[1]).head == "\"Angle\"";
                    return fixed_weights->empty() || angle != ((*fixed_weights)[leg] >= 0);
                };
                if (std::any_of(ends.begin(), ends.end(), shifts)) continue;
            }
            factors.push_back(a.pow(bracket, power));
            for (Id ep : a.node(bracket).args) {
                const int leg = a.leg(a.node(ep).args[2]) - 1;
                if (power > static_cast<unsigned>(free_spins[leg])) return false;
                free_spins[leg] -= static_cast<int>(power);
            }
        }
        if (factors.empty()) return false;
        factor = a.mul(std::move(factors));
        return true;
    }

    void append(Algebra &a, Id scalar, int numerator_dimension, int original_poles, int pairs,
                const std::vector<int> &weights, const std::vector<int> &legs,
                std::set<Id> &extra, std::size_t extra_limit) {
        // Move from the cut's pole product to a product of k active
        // poles. Two extra numerator dimensions balance each added pole.
        for (int k = 1; k <= static_cast<int>(poles.size()); ++k) {
            const int degree = numerator_dimension + 2 * (k - original_poles) - pairs;
            if (degree < 0 || degree > 2 || degree >= 2 * k ||
                !generated.emplace(scalar, k, degree).second) continue;
            if (!numerators.count(degree))
                numerators[degree] = spin_tensors(a, free_spins, degree, weights, legs, 0, false, 4096);
            if (std::none_of(numerators.at(degree).begin(), numerators.at(degree).end(),
                             [&](const tensor &t) { return t.insertions == degree; })) continue;
            auto append = [&](auto self, std::size_t start, int remaining, Id factor) -> void {
                if (++visits > 16 * extra_limit)
                    throw residue_unsupported("ordered common-bracket subset budget exhausted");
                if (remaining == 0) {
                    for (const auto &t : numerators.at(degree)) {
                        if (t.insertions == degree) extra.insert(a.mul({factor, t.expression}));
                        if (extra.size() > extra_limit)
                            throw residue_unsupported("ordered common-bracket basis budget exhausted");
                    }
                    return;
                }
                for (std::size_t j = start; j + remaining <= poles.size(); ++j)
                    self(self, j + 1, remaining - 1, a.mul({factor, a.pow(poles[j], -1)}));
            };
            append(append, 0, k, a.mul({factor, scalar}));
        }
    }
};

class local_terms {
    Algebra &a;
    const std::vector<int> &weights;
    std::set<Id> physical;
    std::map<Id, std::optional<structure>> classified;
    // A common physical polarization chart can repeat a denominator
    // before cancellation. Count its degree here, then test the assembled
    // amplitude for a simple pole separately on that cut.
    bool allow_repeated_poles;
    static constexpr std::size_t limit = 256;
    std::optional<structure> inspect(Id id) {
        const auto &n = a.node(id);
        if (leg_independent_scalar(a, id))
            return structure{};
        if (n.head == "PropDen" || n.head == "MomProd" || n.head == "Mandelstahm")
            return structure{2, {}};
        if (n.head == "SpinorChain" && n.args.size() >= 2) {
            int degree = static_cast<int>(n.args.size()) - 2;
            for (auto it = n.args.begin() + 1; it < n.args.end() - 1; ++it)
                if (a.node(*it).head != "Mom")
                    return {};
            for (Id endpoint : {n.args.front(), n.args.back()}) {
                const auto &s = a.node(endpoint);
                if (s.head != "Spinor" || s.args.size() != 3)
                    return {};
                if (s.args[1] != a.atom("\"Angle\"") && s.args[1] != a.atom("\"Square\""))
                    return {};
                const int leg = a.leg(s.args[2]) - 1;
                if (leg < 0 || leg >= int(a.masses().size()))
                    return {};
                if (a.masses()[leg] == a.integer(0)) {
                    if (a.node(s.args[0]).head != "\"Helicity\"" || weights.empty())
                        return {};
                    const bool angle = a.node(s.args[1]).head == "\"Angle\"";
                    degree += angle != (weights[leg] >= 0);
                } else if (a.node(s.args[0]).head != "\"Spin\"")
                    return {};
            }
            return structure{degree, {}};
        }
        if (n.head == "Power" && n.args.size() == 2) {
            mpq_class power;
            if (!a.number(n.args[1], power) || power.get_den() != 1 || abs(power) > 32)
                return {};
            if ((power == -1 || (allow_repeated_poles && power < 0)) &&
                physical.count(allow_repeated_poles ? canonical_propagator(a, n.args[0]) : n.args[0]))
                return structure{2 * static_cast<int>(power.get_num().get_si()), {n.args[0]}};
            if (power <= 0)
                return {};
            auto value = classify(n.args[0]);
            if (!value || !value->poles.empty())
                return {};
            value->degree *= power.get_num().get_si();
            return value;
        }
        if (n.head != "Times" && n.head != "Plus")
            return {};
        structure result;
        const bool sum = n.head == "Plus";
        if (sum)
            result.degree = std::numeric_limits<int>::min();
        for (Id child : n.args) {
            auto value = classify(child);
            if (!value)
                return {};
            result.degree = sum ? std::max(result.degree, value->degree) : result.degree + value->degree;
            for (Id pole : value->poles)
                if (!result.poles.insert(pole).second && !sum && !allow_repeated_poles)
                    return {};
        }
        return result;
    }
    std::optional<structure> classify(Id id) {
        auto it = classified.find(id);
        if (it != classified.end())
            return it->second;
        return classified.emplace(id, inspect(id)).first->second;
    }
    // Expand only a bounded set of additive alternatives. A declined
    // direction leaves the original target intact for all residue checks.
    ids terms(Id id, bool open_powers, bool &expanded_power) {
        const auto &n = a.node(id);
        const bool sum = n.head == "Plus";
        ids repeated;
        if (!sum && n.head != "Times") {
            mpq_class exponent;
            if (!open_powers || n.head != "Power" || n.args.size() != 2 ||
                a.node(n.args.front()).head != "Plus" || !a.number(n.args.back(), exponent) ||
                exponent.get_den() != 1 || exponent <= 1 || exponent > 4)
                return {id};
            repeated.assign(exponent.get_num().get_ui(), n.args.front());
            expanded_power = true;
        }
        ids result;
        if (!sum) result.push_back(a.integer(1));
        for (Id child : repeated.empty() ? n.args : repeated) {
            auto part = terms(child, open_powers, expanded_power);
            if (sum) {
                if (part.empty() || part.size() + result.size() > limit)
                    return {};
                result.insert(result.end(), part.begin(), part.end());
            } else {
                if (part.empty() || result.size() > limit / part.size())
                    return {};
                ids product;
                for (Id x : result)
                    for (Id y : part)
                        product.push_back(a.mul({x, y}));
                result = std::move(product);
            }
        }
        return result;
    }

  public:
    local_terms(Algebra &a, const std::vector<int> &w, const std::vector<cut> &cuts, bool allow_repeated = false)
        : a(a), weights(w), allow_repeated_poles(allow_repeated) {
        for (const auto &c : cuts)
            physical.insert(allow_repeated ? canonical_propagator(a, c.propagator) : c.propagator);
    }
    bool decays_under_shift(Id expression) {
        const auto value = classify(expression);
        return value && value->degree < 0;
    }
    std::set<Id> poles(Id column) {
        const auto value = classify(column);
        if (!value)
            throw residue_unsupported("unclassified numerator in ordered fit");
        return value->poles;
    }

    // A regular part of a cut numerator can cancel its propagator. Enumerate
    // the lower-degree numerators on the remaining poles with exactly the
    // scalar factors and dimensions present in the sewn amplitude.
    ids columns(const std::vector<cut> &cuts, const std::vector<int> &spins, retained_basis basis) {
        std::set<Id> unique;
        if (basis == retained_basis::whole_products) {
            // A complete sewn product can pass the shift bound while its expanded
            // spinor monomials would exhaust the column budget. Keep it as one column.
            for (const auto &cut : cuts) {
                const auto shape = classify(cut.target);
                if (shape && shape->degree < 0 && !shape->poles.empty())
                    unique.insert(cut.target);
            }
            return {unique.begin(), unique.end()};
        }
        std::vector<int> legs(spins.size());
        std::iota(legs.begin(), legs.end(), 0);
        const int pairs = std::accumulate(spins.begin(), spins.end(), 0) / 2;
        std::map<int, std::vector<tensor>> numerators;
        std::set<Id> extra;
        const bool factored = basis == retained_basis::shared_brackets;
        shared_bracket_basis shared;
        if (factored && !shared.initialize(a, cuts, spins)) return {};
        const bool regular = basis == retained_basis::mass_regular;
        std::set<Id> fermion_masses;
        if (regular) {
            for (std::size_t i = 0; i < spins.size(); ++i)
                if (spins[i] == 1 && a.masses()[i] != a.integer(0))
                    fermion_masses.insert(a.masses()[i]);
            if (fermion_masses.empty()) return {};
        }
        std::map<Id, bool> allowed;
        auto mass_regular = [&](Id x) {
            auto it = allowed.find(x);
            if (it != allowed.end()) return it->second;
            const bool finite = std::none_of(fermion_masses.begin(), fermion_masses.end(),
                                             [&](Id mass) { return has_inverse_mass(a, x, mass); });
            return allowed.emplace(x, finite).first->second;
        };
        const std::size_t extra_limit = (regular || basis == retained_basis::quadratic_remainders) ? 4096 : 2048;
        const bool open_powers = basis == retained_basis::polynomial_remainders;
        const bool compact = basis == retained_basis::compact_expanded || open_powers;
        // Skip a second tensor search when bounded expansion adds no directions.
        std::vector<ids> by_cut;
        if (open_powers) {
            bool any = false;
            for (const auto &c : cuts) {
                bool expanded = false;
                by_cut.push_back(terms(c.target, true, expanded));
                any |= expanded && !by_cut.back().empty();
            }
            if (!any) return {};
        }
        // Match the final column order when the full span exceeds its budget.
        // The node ID breaks size ties, so trimming in batches keeps the same subset.
        auto trim = [&] {
            ids sorted(extra.begin(), extra.end());
            auto smaller = [&](Id l, Id r) {
                const auto left = a.cost(l), right = a.cost(r);
                return left != right ? left < right : l < r;
            };
            std::nth_element(sorted.begin(), sorted.begin() + extra_limit, sorted.end(), smaller);
            extra.clear();
            extra.insert(sorted.begin(), sorted.begin() + extra_limit);
        };
        for (std::size_t i = 0; i < cuts.size(); ++i) {
            const auto &c = cuts[i];
            std::map<std::set<Id>, ids> groups;
            auto collect = [&](Id x, bool group) {
                auto value = classify(x);
                if (value && value->degree < 0 && !value->poles.empty() && (!regular || mass_regular(x))) {
                    unique.insert(x);
                    if (group)
                        groups[value->poles].push_back(x);
                }
            };
            collect(c.target, false);
            bool expanded = false;
            const auto cut_terms = open_powers ? std::move(by_cut[i]) : terms(c.target, false, expanded);
            for (Id t : cut_terms) {
                collect(t, true);
                if (basis == retained_basis::sewn)
                    continue;
                const auto shape = classify(t);
                if (!shape || shape->poles.empty())
                    continue;
                const auto &node = a.node(t);
                if (node.head != "Times")
                    continue;
                int numerator_dimension = 0;
                ids scalars;
                bool monomial = true;
                for (Id f : node.args) {
                    if (leg_independent_scalar(a, f)) {
                        mpq_class number;
                        if (!a.number(f, number))
                            scalars.push_back(f);
                        continue;
                    }
                    const auto &factor = a.node(f);
                    Id base = f;
                    int exponent = 1;
                    if (factor.head == "Power") {
                        base = factor.args.front();
                        mpq_class power;
                        if (!a.number(factor.args.back(), power) || power.get_den() != 1) {
                            monomial = false;
                            break;
                        }
                        exponent = power.get_num().get_si();
                        if (exponent == -1 && shape->poles.count(base))
                            continue;
                    }
                    const auto &kin = a.node(base);
                    if (kin.head == "SpinorChain")
                        numerator_dimension += (static_cast<int>(kin.args.size()) - 1) * exponent;
                    else if (kin.head == "PropDen" || kin.head == "Mandelstahm" || kin.head == "MomProd")
                        numerator_dimension += 2 * exponent;
                    else {
                        monomial = false;
                        break;
                    }
                }
                if (!monomial || (regular && !mass_regular(a.mul(scalars))))
                    continue;
                if (factored) {
                    shared.append(a, a.mul(scalars), numerator_dimension, static_cast<int>(shape->poles.size()),
                                  pairs, weights, legs, extra, extra_limit);
                    continue;
                }
                auto complete = [&](int removed, Id omitted) {
                    const int degree = numerator_dimension - 2 * removed - pairs;
                    const int k = static_cast<int>(shape->poles.size()) - removed;
                    const int max_degree = basis == retained_basis::linear_remainders ? 1 : 2;
                    if (degree < 0 || degree > max_degree || degree >= 2 * k)
                        return;
                    if (!numerators.count(degree))
                        numerators[degree] = spin_tensors(a, spins, degree, weights, legs, 0, true, 2048);
                    ids coefficient = scalars;
                    for (Id pole : shape->poles)
                        if (!removed || pole != omitted)
                            coefficient.push_back(a.pow(pole, -1));
                    const Id factor = a.mul(std::move(coefficient));
                    for (const auto &num : numerators.at(degree))
                        if (num.insertions == degree)
                            extra.insert(a.mul({factor, num.expression}));
                };
                // On the cut, a term proportional to its inverse propagator is invisible.
                // In the regular-remainder pass, spend the basis budget only on the
                // lower-pole directions exposed when that factor cancels.
                // Without inverse fermion masses, try the full allowed numerator as well.
                if (basis == retained_basis::expanded || regular || compact)
                    complete(0, 0);
                for (Id omitted : shape->poles)
                    complete(1, omitted);
                if (extra.size() > extra_limit && !compact)
                    return {};
                if (compact && extra.size() > 2 * extra_limit)
                    trim();
            }
            for (auto &entry : groups)
                unique.insert(a.add(std::move(entry.second)));
            if (unique.size() > limit)
                return {};
        }
        if (compact && extra.size() > extra_limit)
            trim();
        unique.insert(extra.begin(), extra.end());
        ids columns(unique.begin(), unique.end());
        std::stable_sort(columns.begin(), columns.end(), [&](Id l, Id r) { return a.cost(l) < a.cost(r); });
        return columns;
    }
};
} // namespace

bool ordered_cubic_boundary(Algebra& a, Id expression, const std::vector<int>& weights,
                            const std::vector<pole_fit::cut>& cuts) {
    return local_terms(a, weights, cuts, true).decays_under_shift(expression);
}

std::optional<ordered_spin_factor> shared_shift_factor(Algebra &a, const std::vector<pole_fit::cut> &cuts,
                                                      const std::vector<int> &spins, const std::vector<int> &weights) {
    shared_bracket_basis basis;
    if (!basis.initialize(a, cuts, spins, &weights)) return {};
    return ordered_spin_factor{basis.factor, std::move(basis.free_spins)};
}

std::optional<Id> fit_ordered_retained(Algebra &a, const std::vector<pole_fit::cut> &cuts,
                                       const std::vector<int> &weights, const std::vector<int> &spins,
                                       retained_basis basis, pole_fit::parameter_grid &points,
                                       const pole_fit::samples &controls, const pole_fit::samples &audit,
                                       factorization_report &report) {
    using namespace pole_fit;
    using system = fit_detail::modular_system;
    local_terms source(a, weights, cuts);
    const auto columns = source.columns(cuts, spins, basis);
    if (columns.empty())
        return {};
    std::vector<std::vector<std::size_t>> support(cuts.size());
    for (std::size_t j = 0; j < columns.size(); ++j) {
        const auto poles = source.poles(columns[j]);
        for (std::size_t i = 0; i < cuts.size(); ++i)
            if (poles.count(cuts[i].propagator))
                support[i].push_back(j);
    }
    system constraints(columns.size());
    const Id zero = a.integer(0);
    Id retained = zero;
    std::vector<std::size_t> next_chart(cuts.size());
    for (std::size_t i = 0; i < cuts.size(); ++i) {
        if (agrees(a, cuts[i], retained, controls, 11749, report))
            continue;
        Id candidate = retained;
        std::size_t deficit = i;
        bool matched = false;
        for (std::size_t batch = 0; batch < columns.size() + 16; ++batch) {
            // A new solution can expose an unconstrained direction on an
            // earlier cut. Add that cut's missing constraint to the same fit.
            ids probes;
            for (auto j : support[deficit])
                probes.push_back(columns[j]);
            probes.push_back(cuts[deficit].target);
            unsigned regular = 0;
            for (unsigned tries = 0; tries < 64 && regular < 4; ++tries) {
                const auto sample = next_chart[deficit]++;
                try {
                    auto row = modular_residue_sample(a, cuts[deficit].shell, probes, 36871 + sample,
                                                      points[(sample / 4) % 24]);
                    ++regular;
                    ++report.training_samples;
                    std::vector<system::word> dense(columns.size() + 1);
                    for (std::size_t j = 0; j < support[deficit].size(); ++j)
                        dense[support[deficit][j]] = row[j];
                    dense.back() = row.back();
                    if (!constraints.add_row(std::move(dense)))
                        return {};
                } catch (const residue_singular &) {
                }
            }
            if (!regular)
                return {};
            const auto solution = constraints.solution();
            if (!solution)
                continue;
            ids sum;
            for (std::size_t j = 0; j < columns.size(); ++j)
                if ((*solution)[j] != 0)
                    sum.push_back(a.mul({a.exact((*solution)[j]), columns[j]}));
            candidate = a.add(std::move(sum));
            matched = true;
            for (std::size_t j = i + 1; j-- > 0;)
                if (!agrees(a, cuts[j], candidate, controls, 11749, report)) {
                    deficit = j;
                    matched = false;
                    break;
                }
            if (matched)
                break;
        }
        if (!matched)
            return {};
        ++report.retained_updates;
        retained = candidate;
    }
    for (const auto &c : cuts)
        if (!agrees(a, c, retained, audit, 90053, report))
            return {};
    report.candidates += columns.size();
    report.rank = constraints.rank();
    return retained;
}
} // namespace hepcat
