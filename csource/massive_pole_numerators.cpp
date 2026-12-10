#include "massive_pole_numerators.hpp"
#include "pole_fit.hpp"
#include "chart_scalar.hpp"
#include "color_basis.hpp"
#include "modular_fit.hpp"
#include "high_energy_contacts.hpp"
#include "permutation_sum.hpp"
#include "validation_inventory.hpp"

#include <algorithm>
#include <functional>
#include <limits>
#include <iterator>
#include <numeric>
#include <set>
#include <tuple>

namespace hepcat {
namespace pole_fit {
using system = fit_detail::modular_system;
struct edge {
    int first, last, insertions;
    Id chain;
    bool first_reference = false, last_reference = false;
};

// Enumerate tensors of the declared external spin degrees. Momentum conservation
// eliminates the last slash momentum. Endpoint Dirac equations eliminate an
// adjacent slash on the same leg. Scalars have no spinor endpoints.
std::vector<tensor> spin_tensors(Algebra &a, const std::vector<int> &spins, int budget,
                                 const std::vector<int> &chirality, const std::vector<int> &order, int spectator,
                                 bool mixed_vector_indices, std::size_t max_terms, bool opposite_null_references) {
    const int count = static_cast<int>(spins.size());
    auto endpoint = [&](int i, int ch) {
        return a.call("Spinor",
                      {a.atom(a.masses()[order[i]] == a.integer(0) ? "\"Helicity\"" : "\"Spin\""),
                       a.atom(ch ? "\"Square\"" : "\"Angle\""), a.integer(order[i] + 1)});
    };
    auto momentum = [&](int i) { return a.call("Mom", {a.integer(order[i] + 1)}); };
    std::vector<edge> edges;
    for (int i = 0; i < count; ++i)
        if (spins[i])
            for (int j = i + 1; j < count; ++j)
                if (spins[j])
                    for (int ch : {0, 1})
                        edges.push_back({i, j, 0, a.call("SpinorChain", {endpoint(i, ch), endpoint(j, ch)})});
    if (budget >= 1)
        for (int i = 0; i < count; ++i)
            if (spins[i])
                for (int j = 0; j < count; ++j)
                    if (spins[j])
                        for (int k = 0; k < count - 1; ++k)
                            if (k != i && k != j)
                                edges.push_back(
                                    {i, j, 1,
                                     a.call("SpinorChain", {endpoint(i, 0), momentum(k), endpoint(j, 1)})});
    if (budget >= 2)
        for (int i = 0; i < count; ++i)
            if (spins[i])
                for (int j = i; j < count; ++j)
                    if (spins[j])
                        for (int k = 0; k < count - 1; ++k)
                            if (k != i)
                                for (int l = 0; l < count - 1; ++l)
                                    if (l != j && l != k)
                                        for (int ch : {0, 1})
                                            edges.push_back(
                                                {i, j, 2,
                                                 a.call("SpinorChain", {endpoint(i, ch), momentum(k),
                                                                        momentum(l), endpoint(j, ch)})});
    const bool project_null = spectator != 0 || opposite_null_references;
    if (!chirality.empty()) {
        auto wrong_helicity = [&](int leg, Id endpoint) {
            if (project_null && spins[leg] == 2) return false;
            return a.masses()[order[leg]] == a.integer(0) &&
                   (chirality[leg] > 0) != (a.node(endpoint).args[1] == a.atom("\"Angle\""));
        };
        edges.erase(std::remove_if(edges.begin(), edges.end(), [&](const edge &e) {
            const auto &ends = a.node(e.chain).args;
            return wrong_helicity(e.first, ends.front()) || wrong_helicity(e.last, ends.back());
        }), edges.end());
    }
    // For a null vector k, build tensors linear in its physical spinor
    // and in the opposite-chirality reference p_s |k] (or p_s |k>).
    // Their normalization is [k|p_s|k>. No reference spinor survives.
    std::vector<Id> normalizers;
    std::vector<bool> is_polarization(count, false);
    std::vector<int> reference_count(count), partner(count, -1);
    // With opposite helicities the other leg supplies a fixed ALT endpoint.
    // The bracket denominator removes its little-group weight, leaving the
    // required weight on the radiating leg. All labels here are tensor slots.
    if (opposite_null_references) {
        if (chirality.size() != spins.size()) return {};
        for (int k = 0; k < count; ++k) {
            if (spins[k] != 2 || a.masses()[order[k]] != a.integer(0)) continue;
            for (int offset = 1; offset < count; ++offset) {
                const int q = (k + offset) % count;
                if (spins[q] == 2 && a.masses()[order[q]] == a.integer(0) && chirality[q] == -chirality[k]) {
                    partner[k] = q;
                    break;
                }
            }
            if (partner[k] < 0) return {};
        }
    }
    for (int i = 0; i < count; ++i) {
        if (spins[i] != 2) continue;
        const bool null = a.masses()[order[i]] == a.integer(0);
        is_polarization[i] = null ? project_null : mixed_vector_indices;
        if (partner[i] >= 0) {
            const int ch = chirality[i] > 0 ? 1 : 0;
            normalizers.push_back(a.pow(a.call("SpinorChain", {endpoint(i, ch), endpoint(partner[i], ch)}), -1));
        } else if (null && spectator) {
            Id slash = a.call("Mom", {a.integer(spectator)});
            normalizers.push_back(a.pow(a.call("SpinorChain", {endpoint(i, 1), slash, endpoint(i, 0)}), -1));
        }
    }
    if (project_null || mixed_vector_indices) {
        // Count the two slots on the original spinor word. Projecting a
        // right endpoint can wrap the whole chain in a minus sign.
        auto mark = [&](int leg, Id spinor, bool &project) {
            if (!is_polarization[leg]) return false;
            if (a.masses()[order[leg]] != a.integer(0)) return spinor == endpoint(leg, 0);
            project = spinor != endpoint(leg, chirality[leg] > 0 ? 0 : 1);
            return project;
        };
        for (auto &e : edges) {
            auto word = a.node(e.chain).args;
            bool left = false, right = false;
            e.first_reference = mark(e.first, word.front(), left);
            e.last_reference = mark(e.last, word.back(), right);
            if (!left && !right) continue;
            if (opposite_null_references) {
                auto reference = [&](int k) { return endpoint(partner[k], chirality[k] > 0 ? 1 : 0); };
                if (left) word.front() = reference(e.first);
                if (right) word.back() = reference(e.last);
                e.chain = a.call("SpinorChain", std::move(word));
                continue;
            }
            const Id slash = a.call("Mom", {a.integer(spectator)});
            if (left) {
                word.front() = endpoint(e.first, chirality[e.first] > 0 ? 0 : 1);
                word.insert(word.begin() + 1, slash);
            }
            if (right) {
                word.back() = endpoint(e.last, chirality[e.last] > 0 ? 0 : 1);
                word.insert(word.end() - 1, slash);
            }
            e.chain = a.call("SpinorChain", std::move(word));
            if (right) e.chain = a.mul({a.integer(-1), e.chain});
        }
    }
    std::vector<tensor> result;
    std::set<Id> seen;
    auto append = [&](Id x, int degree) {
        if (seen.insert(x).second) {
            if (max_terms && result.size() >= max_terms)
                throw residue_unsupported("ordered spinor numerator budget exhausted");
            result.push_back({x, degree - static_cast<int>(normalizers.size())});
        }
    };
    auto left = spins;
    ids factors = normalizers;
    auto build = [&](auto self, std::size_t first, int remaining) -> void {
        if (std::all_of(left.begin(), left.end(), [](int k) { return k == 0; })) {
            if (project_null || mixed_vector_indices)
                for (int leg = 0; leg < count; ++leg)
                    if (is_polarization[leg] && reference_count[leg] != 1) return;
            Id product = a.mul(factors);
            append(product, budget - remaining);
            if (remaining >= 2)
                for (int k = 0; k < count - 1; ++k)
                    for (int l = k + 1; l < count - 1; ++l)
                        append(a.mul({product, a.call("MomProd", {a.integer(order[k] + 1), a.integer(order[l] + 1)})}),
                               budget - remaining + 2);
            return;
        }
        for (std::size_t j = first; j < edges.size(); ++j) {
            const auto &e = edges[j];
            if (e.insertions > remaining || !left[e.first] || !left[e.last] ||
                (e.first == e.last && left[e.first] < 2))
                continue;
            --left[e.first];
            --left[e.last];
            factors.push_back(e.chain);
            if (e.first_reference) ++reference_count[e.first];
            if (e.last_reference) ++reference_count[e.last];
            self(self, j, remaining - e.insertions);
            if (e.first_reference) --reference_count[e.first];
            if (e.last_reference) --reference_count[e.last];
            factors.pop_back();
            ++left[e.first];
            ++left[e.last];
        }
    };
    build(build, 0, budget);
    if (!chirality.empty() && std::find(spins.begin(), spins.end(), 2) != spins.end())
        std::stable_sort(result.begin(), result.end(), [&](tensor x, tensor y) {
            return std::make_pair(x.insertions, a.cost(x.expression)) <
                   std::make_pair(y.insertions, a.cost(y.expression));
        });
    return result;
}

// Collect the model scalar monomials multiplying terms with a simple selected
// pole. All kinematic heads remain opaque, so this never expands the amplitude.
using monomial = std::map<Id, int>;
using term = std::pair<int, monomial>;
class scalar_support {
    Algebra &a;
    Id pole, root2;
    std::map<Id, std::set<term>> memo;

    const std::set<term> &signatures(Id x) {
        if (auto it = memo.find(x); it != memo.end())
            return it->second;
        const auto &n = a.node(x);
        std::set<term> out{{0, {}}};
        if (x == pole)
            out = {{1, {}}};
        else if (n.head == "ModelParameter" || x == root2 || n.head == "I" || n.head == "System`I")
            out = {{0, {{x, 1}}}};
        else if (n.head == "Times") {
            for (Id arg : n.args) {
                const auto &part = signatures(arg);
                std::set<term> next;
                for (const auto &p : out)
                    for (const auto &q : part) {
                        auto combined = p;
                        combined.first += q.first;
                        for (auto [k, e] : q.second)
                            combined.second[k] += e;
                        next.insert(std::move(combined));
                        if (next.size() > 512)
                            throw residue_unsupported("simple-pole scalar support budget");
                    }
                out = std::move(next);
            }
        } else if (n.head == "Plus") {
            out.clear();
            for (Id arg : n.args) {
                const auto &part = signatures(arg);
                out.insert(part.begin(), part.end());
                if (out.size() > 512)
                    throw residue_unsupported("simple-pole scalar support budget");
            }
        } else if (n.head == "Power" && n.args.size() == 2) {
            mpq_class exponent;
            if (a.number(n.args[1], exponent) && exponent.get_den() == 1 && abs(exponent) < 16) {
                const auto &base = signatures(n.args[0]);
                if (base.size() == 1) {
                    auto value = *base.begin();
                    int power = exponent.get_num().get_si();
                    value.first *= power;
                    for (auto &kv : value.second)
                        kv.second *= power;
                    out = {std::move(value)};
                }
            }
        }
        return memo.emplace(x, std::move(out)).first->second;
    }

  public:
    scalar_support(Algebra &tree, Id denominator)
        : a(tree), pole(denominator), root2(a.parse("Power[2,Rational[1,2]]")) {}
    ids factors(Id seed, Id target, const std::set<Id> &masses, Id unit, int required_order = -1) {
        std::set<monomial> normalized;
        for (Id x : {seed, target})
            for (auto [order, m] : signatures(x)) {
                if (order != required_order)
                    continue;
                int dimension = 0;
                for (auto [k, e] : m)
                    if (masses.count(k))
                        dimension += e;
                m[unit] -= dimension;
                for (auto it = m.begin(); it != m.end();) {
                    if (it->first == root2)
                        it->second = (it->second % 2 + 2) % 2;
                    if (!it->second)
                        it = m.erase(it);
                    else
                        ++it;
                }
                normalized.insert(std::move(m));
            }
        ids out;
        for (const auto &m : normalized) {
            ids f;
            for (auto [k, e] : m)
                f.push_back(a.pow(k, e));
            out.push_back(a.mul(f));
        }
        std::stable_sort(out.begin(), out.end(), [&](Id x, Id y) { return a.cost(x) < a.cost(y); });
        return out;
    }
};

ids local_scalar_weights(Algebra& a, Id seed, Id target, const std::set<Id>& masses, Id unit) {
    // The sentinel cannot occur in an amplitude, so all signatures have order zero.
    scalar_support support(a, std::numeric_limits<Id>::max());
    return support.factors(seed, target, masses, unit, 0);
}

struct tensor_solution {
    ids columns;
    std::vector<system::word> weights;
};
bool agrees(Algebra &a, const cut &channel, Id candidate, const samples &points, unsigned start,
            factorization_report &report) {
    for (std::size_t i = 0; i < points.size(); ++i)
        for (unsigned branch = 0; branch < 4; ++branch) {
            bool tested = false;
            for (unsigned retry = 0; retry < 32 && !tested; ++retry)
                try {
                    const auto r = residue_components(a, channel.shell, {candidate, channel.target},
                                                      start + 4096 * i + branch + 4 * retry, points[i]);
                    ++report.validation_samples;
                    if (r[0] != r[1])
                        return false;
                    tested = true;
                } catch (const residue_singular &) {
                }
            if (!tested)
                return false;
        }
    return true;
}

std::optional<tensor_solution> fit_tensors(Algebra &a, const cut &channel, Id seed, const ids &basis,
                                           const bindings &point, unsigned start, bool previously_independent,
                                           factorization_report &report) {
    ids columns{channel.target, seed};
    columns.insert(columns.end(), basis.begin(), basis.end());
    system fit(basis.size());
    unsigned dependent = 0;
    for (std::size_t j = 0; j < 4 * basis.size() + 110; ++j)
        try {
            auto r = modular_residue_sample(a, channel.shell, columns, start + j, point);
            const auto rhs = r[0] >= r[1] ? r[0] - r[1] : r[0] + (system::prime - r[1]);
            r.erase(r.begin(), r.begin() + 2);
            r.push_back(rhs);
            const auto rank = fit.rank();
            ++report.training_samples;
            if (!fit.add_row(std::move(r))) return {};
            dependent = rank == fit.rank() ? dependent + 1 : 0;
            if (previously_independent ? fit.rank() != basis.size() : dependent < 5)
                continue;
            tensor_solution result;
            const auto weights = fit.residues();
            for (std::size_t k = 0; k < weights.size(); ++k)
                if (weights[k] || previously_independent) {
                    result.columns.push_back(basis[k]);
                    result.weights.push_back(weights[k]);
                }
            return result;
        } catch (const residue_singular &) {
        }
    return {};
}

// Identify the coefficient component in Q(sqrt(2),i) before fitting rational
// weights. All bare massive spin tensors on the rational chart are rational.
std::optional<unsigned> residual_phase(Algebra &a, const cut &channel, Id seed, const bindings &point) {
    for (unsigned j = 0; j < 32; ++j)
        try {
            const auto v = residue_components(a, channel.shell, {channel.target, seed}, 27000 + j, point);
            std::optional<unsigned> phase;
            for (unsigned c = 0; c < 4; ++c)
                if (v[0][c] != v[1][c]) {
                    if (phase)
                        return {};
                    phase = c;
                }
            if (phase)
                return phase;
        } catch (const residue_singular &) {
        }
    return {};
}

ids scalar_weights(Algebra &a, const cut &channel, Id seed, const std::set<Id> &masses, Id unit,
                   const bindings &point, unsigned phase, bool include_ratios, bool fermions) {
    scalar_support support(a, channel.propagator);
    auto factors = support.factors(seed, channel.target, masses, unit);
    chart_detail::Parameters values(a, 0, point);
    const auto root2 = a.parse("Power[2,Rational[1,2]]");
    for (Id &q : factors) {
        auto value = values.value(q);
        unsigned k = 0;
        while (k < 4 && !value.c[k])
            ++k;
        if (k == 4)
            return {};
        if ((phase ^ k) & 1)
            q = a.mul({q, root2});
        if ((phase ^ k) & 2)
            q = a.mul({q, a.atom("I")});
    }
    if (include_ratios) {
        // Removing two slashes can also introduce a squared mass from a
        // different external leg. Test those weights against additional model
        // assignments rather than fixing that ratio to its numerical value.
        const auto originals = factors;
        std::set<Id> seen(originals.begin(), originals.end());
        for (Id mass : masses)
            if (mass != unit && mass != a.integer(0))
                for (int exponent : {-2, 2, -1, 1}) {
                    if (!fermions && std::abs(exponent) == 1)
                        continue;
                    for (Id q : originals) {
                        Id next = a.mul({q, a.pow(mass, exponent), a.pow(unit, -exponent)});
                        if (seen.insert(next).second)
                            factors.push_back(next);
                    }
                }
    }
    return factors;
}

ids ordered_polarization_couplings(Algebra& a, const cut& channel, Id seed,
                                  const std::set<Id>& masses, Id unit, const bindings& point) {
    const auto phase = residual_phase(a, channel, seed, point);
    return phase ? scalar_weights(a, channel, seed, masses, unit, point, *phase, false, true) : ids{};
}

std::optional<Id> pole_correction(Algebra &a, const cut &channel, Id seed, const std::vector<tensor> &tensors,
                                  const std::set<Id> &masses, Id unit, int spinor_pairs, parameter_grid &points,
                                  const samples &controls, bool include_ratios, bool fermions, factorization_report &report) {
    if (agrees(a, channel, seed, {points[0], points[1]}, 17015, report))
        return a.integer(0);
    const auto phase = residual_phase(a, channel, seed, points[0]);
    if (!phase)
        return {};
    const auto factors = scalar_weights(a, channel, seed, masses, unit, points[0], *phase, include_ratios, fermions);
    if (factors.empty())
        return {};
    ids columns;
    std::map<Id,Id> unscaled;
    for (const auto &t : tensors) {
        // A single propagator increases the numerator dimension from 4 - n to 6 - n.
        Id shape = a.mul({t.expression, a.pow(channel.propagator, -1),
                          a.pow(unit, 6 - static_cast<int>(a.masses().size()) - spinor_pairs - t.insertions)});
        Id column = a.mul({shape, factors.front()});
        columns.push_back(column);
        unscaled.emplace(column, shape);
    }
    auto support = fit_tensors(a, channel, seed, columns, points[0], 23124, false, report);
    if (!support || support->columns.empty())
        return {};
    ids ratios;
    for (Id q : factors)
        ratios.push_back(a.mul({q, a.pow(factors.front(), -1)}));
    // Every independent spin tensor is fitted on the same model parameter
    // grid. Factor that common matrix once with one right-hand side per tensor.
    const auto tensor_count = support->columns.size();
    system coefficients(ratios.size(), tensor_count);
    const auto sample_limit = std::clamp<std::size_t>(ratios.size() + 12, 48, 512);
    for (std::size_t i = 0; i < sample_limit; ++i) {
        const auto fitted =
            i ? fit_tensors(a, channel, seed, support->columns, points[i], 33000 + 701 * i, true, report)
              : support;
        if (!fitted || fitted->weights.size() != tensor_count)
            return {};
        chart_detail::Parameters values(a, 0, points[i]);
        std::vector<system::word> row;
        row.reserve(ratios.size() + tensor_count);
        for (Id q : ratios) {
            const auto scalar = values.value(q);
            if (!scalar.rational()) return {};
            row.push_back(system::field(scalar.c[0]));
        }
        row.insert(row.end(), fitted->weights.begin(), fitted->weights.end());
        if (!coefficients.add_row(std::move(row))) return {};
        ids terms;
        for (std::size_t k = 0; k < tensor_count; ++k) {
            const auto solution = coefficients.solution(k);
            if (!solution) break;
            ids prefactor;
            for (std::size_t j = 0; j < solution->size(); ++j)
                if ((*solution)[j] != 0)
                    prefactor.push_back(a.mul({a.exact((*solution)[j]), factors[j]}));
            // The common scalar normalized the fitting matrix. Cancel it
            // analytically before emitting the numerator, including when the
            // model sets that coupling to zero.
            terms.push_back(a.mul({a.add(prefactor), unscaled.at(support->columns[k])}));
        }
        if (terms.size() != tensor_count) continue;
        Id correction = a.add(terms);
        if (agrees(a, channel, a.add({seed, correction}), controls, 73121, report))
            return correction;
    }
    return {};
}

// A completed correction can be transported between cuts related by an
// identical-boson exchange. The seed need not respect that exchange off shell,
// so verify the transported correction on the destination cut before using it.
std::optional<Id> exchange_correction(Algebra &a, const cut &channel, Id seed,
                                      const std::vector<cut> &channels, const ids &completed,
                                      const std::vector<std::vector<int>> &permutations,
                                      const samples &controls, factorization_report &report) {
    std::vector<int> labels(a.masses().size());
    std::iota(labels.begin(), labels.end(), 1);
    for (std::size_t j = 1; j < completed.size(); ++j) {
        const auto &other = channels[j - 1];
        if (completed[j] == a.integer(0) || other.shell.mass != channel.shell.mass)
            continue;
        for (const auto &order : permutations) {
            if (permute_current(a, other.propagator, labels, order) != channel.propagator)
                continue;
            const auto trial = permute_current(a, completed[j], labels, order);
            if (trial && agrees(a, channel, a.add({seed, *trial}), controls, 43513, report))
                return trial;
        }
    }
    return {};
}

samples model_points(Algebra &a, const model &vertices, const ids &roots, const std::vector<unsigned> &starts,
                     bool probe_each_input) {
    std::set<std::string> names;
    std::set<Id> seen;
    auto visit = [&](auto self, Id x) -> void {
        if (!seen.insert(x).second)
            return;
        const auto &n = a.node(x);
        if (n.head == "ModelParameter")
            names.insert(a.format(x));
        else
            for (Id child : n.args)
                self(self, child);
    };
    for (Id x : roots)
        visit(visit, x);
    samples result;
    const std::vector<std::string> keys(names.begin(), names.end());
    for (auto first : starts) {
        const auto assignments = probe_each_input ? vertices.parameter_probes(keys, first)
                                                  : vertices.high_energy_parameter_points(keys, first);
        for (const auto &settings : assignments) {
            bindings values;
            for (const auto &[key, value] : settings) {
                mpq_class q;
                if (!a.number(a.parse(value), q))
                    return {};
                values.emplace(a.parse(key), q);
            }
            if (values.size() != names.size())
                return {};
            result.push_back(std::move(values));
        }
    }
    return result;
}
// The spin weight of a radiated vector can be carried by a single chain
// with that vector at both ends. A slash from each emitting fermion then
// gives the two powers of momentum allowed by the two emission denominators.
bool closed_radiation_chain(Algebra &a, Id expression, int radiation_leg, const std::set<int> &emitters) {
    const auto &n = a.node(expression);
    if (n.head == "Times")
        return std::any_of(n.args.begin(), n.args.end(), [&](Id factor) {
            return closed_radiation_chain(a, factor, radiation_leg, emitters);
        });
    if (n.head != "SpinorChain" || n.args.size() != 4 || n.args.front() != n.args.back())
        return false;
    const auto &end = a.node(n.args.front());
    if (end.head != "Spinor" || a.leg(end.args.back()) != radiation_leg) return false;
    for (unsigned k : {1u, 2u}) {
        const auto &p = a.node(n.args[k]);
        if (p.head != "Mom" || !emitters.count(a.leg(p.args.front()))) return false;
    }
    return true;
}

// A five-point tree with two poles has two disjoint two-leg channels. When a
// lower product uses a reference denominator on its own cut, a sum of its
// off-shell extensions can introduce a nonlocal boundary. Reconstruct from
// local tensors over one pole or a compatible pair. Each successive fit
// preserves earlier residues because its denominators exclude earlier cuts.
std::optional<Id> fit_physical_pairs(Algebra &a, std::vector<cut> channels, Id seed,
                                     const std::vector<tensor> &tensors, const std::set<Id> &masses,
                                     Id unit, int spinor_pairs, parameter_grid &points,
                                     const samples &controls, factorization_report &report, int radiation_leg, bool compact_radiation, bool polarized) {
    auto radiates = [&](const cut &c) {
        return std::find(c.shell.legs.begin(), c.shell.legs.end(), radiation_leg) != c.shell.legs.end();
    };
    if (radiation_leg) {
        std::stable_partition(channels.begin(), channels.end(), [&](const cut &c) { return !radiates(c); });
    }
    for (std::size_t i = 0; i < channels.size(); ++i) {
        const auto &c = channels[i];
        if (agrees(a, c, seed, {points[0], points[1]}, 17015, report))
            continue;
        auto disjoint = [&](const cut &other) {
            const auto &legs = other.shell.legs;
            return std::none_of(c.shell.legs.begin(), c.shell.legs.end(), [&](int leg) {
                return std::find(legs.begin(), legs.end(), leg) != legs.end();
            });
        };
        if (radiation_leg && !radiates(c)) {
            // On an exchange cut, the four-point lower amplitude can contain
            // both emission denominators in the same reduced spinor expression.
            ids inverse_poles;
            std::set<int> emitters;
            for (const auto &other : channels) {
                if (!other.supplied || !radiates(other) || !disjoint(other)) continue;
                inverse_poles.push_back(a.pow(other.propagator, -1));
                for (int leg : other.shell.legs)
                    if (leg != radiation_leg) emitters.insert(leg);
            }
            const auto common = a.mul(inverse_poles);
            const int dimension = 2 * static_cast<int>(inverse_poles.size());
            if (compact_radiation) {
                std::vector<tensor> short_basis;
                for (const auto &t : tensors) {
                    if (t.insertions == 0)
                        for (Id pole : inverse_poles)
                            short_basis.push_back({a.mul({t.expression, pole}), -2});
                    if (t.insertions == 2 && closed_radiation_chain(a, t.expression, radiation_leg, emitters))
                        short_basis.push_back({a.mul({t.expression, common}), t.insertions - dimension});
                }
                if (auto correction = pole_correction(a, c, seed, short_basis, masses, unit, spinor_pairs,
                                                      points, controls, true, true, report)) {
                    seed = a.add({seed, *correction});
                    continue;
                }
            }
            auto basis = tensors;
            for (auto &t : basis) {
                t.expression = a.mul({t.expression, common});
                t.insertions -= dimension;
            }
            auto correction = pole_correction(a, c, seed, basis, masses, unit, spinor_pairs, points,
                                              controls, true, true, report);
            if (!correction) return {};
            seed = a.add({seed, *correction});
            continue;
        }
        std::set<Id> present;
        auto visit = [&](auto self, Id x) -> void {
            if (present.insert(x).second)
                for (Id child : a.node(x).args)
                    self(self, child);
        };
        visit(visit, c.target);
        visit(visit, seed);
        ids neighbors;
        for (std::size_t j = i + 1; j < channels.size(); ++j) {
            const auto &other = channels[j];
            // A regular remainder after matching the exchange cuts may
            // still have two emission denominators sharing the radiated leg.
            if (other.supplied && ((radiation_leg && radiates(other)) ||
                                   ((polarized || present.count(other.propagator)) && disjoint(other))))
                neighbors.push_back(other.propagator);
        }
        std::optional<Id> correction;
        for (int degree = 0; degree <= 2 && !correction; ++degree) {
            std::vector<tensor> basis;
            for (const auto &t : tensors)
                if (t.insertions <= degree)
                    basis.push_back(t);
            for (Id other : neighbors)
                for (const auto &t : tensors)
                    if (t.insertions <= degree)
                        // A second propagator lowers the mass dimension by two.
                        basis.push_back({a.mul({t.expression, a.pow(other, -1)}), t.insertions - 2});
            correction = pole_correction(a, c, seed, basis, masses, unit, spinor_pairs, points, controls,
                                         true, true, report);
        }
        if (!correction)
            return {};
        seed = a.add({seed, *correction});
    }
    return seed;
}

std::optional<Id> attempt_cover(Algebra &a, const amplitude &process, const model &vertices,
                                factorization_report &report, const std::vector<int> &cover,
                                bool physical_pairs, std::vector<int> order = {},
                                const validation_detail::cut_inventory *projected = nullptr, int radiation_leg = 0,
                                bool compact_radiation = false, int spectator = 0, bool mixed_vector_indices = false) {
    const int count = static_cast<int>(process.particles().size());
    if ((count != 4 && count != 5) || vertices.is_feynman())
        return {};
    std::vector<int> spins;
    int anchor = 0, vectors = 0, fermions = 0;
    Id unit = a.integer(0);
    for (const auto &name : process.particles()) {
        const auto &p = vertices.particle(name);
        if (p.spin2 < 0 || p.spin2 > 2 || (p.mass == "0" && p.spin2 != 1 && !radiation_leg && !spectator))
            return {};
        if (cover.empty() && ((p.color != 1 && !projected) || (count == 5 && p.spin2 == 1)))
            return {};
        spins.push_back(p.spin2);
        if (p.spin2 == 0)
            anchor = static_cast<int>(spins.size());
        else if (p.spin2 == 1)
            ++fermions;
        else
            ++vectors;
        if (unit == a.integer(0) && p.mass != "0" && (!cover.empty() || p.spin2 == 2))
            unit = a.parse(p.mass);
    }
    if (!cover.empty()) {
        if (count != 5 || (fermions != 4 && fermions != 2) || (cover.size() != 1 && cover.size() != 3))
            return {};
        if (vectors && !radiation_leg && !spectator)
            unit = a.masses()[std::find(spins.begin(), spins.end(), 2) - spins.begin()];
        anchor = cover.front();
    } else if ((count == 5 && vectors < 3) ||
               (count == 4 && vectors != 4 && fermions != 4 && !(vectors == 2 && fermions == 2)))
        return {};
    if (count == 4 && fermions == 4) {
        // A product of two brackets already has the dimension of a four-fermion
        // pole numerator. A nonzero mass is only a unit for the model weights.
        const auto m = std::find_if(a.masses().begin(), a.masses().end(), [&](Id x) { return x != a.integer(0); });
        if (m != a.masses().end()) unit = *m;
    }
    if (unit == a.integer(0) || process.factorization_products().empty())
        return {};
    if (!anchor) {
        // Prefer the least repeated mass. More exchanges of the remaining
        // identical vectors can then reuse a verified numerator.
        const auto &masses = a.masses();
        auto frequency = [&](Id m) { return std::count(masses.begin(), masses.end(), m); };
        anchor = 1 + static_cast<int>(std::min_element(masses.begin(), masses.end(),
                        [&](Id x, Id y) { return frequency(x) < frequency(y); }) - masses.begin());
    }
    try {
        const auto inventory = projected ? *projected :
            validation_detail::validation_inventory(a, process, amp_expression("0", process.external_masses()));
        // At five points the short side is a pair. Channels containing one
        // fixed external leg cannot coexist in a tree. The same holds for
        // the three pairs of a triangle. Include the full lower products on
        // these cuts and the elementary constructive diagrams on the rest.
        auto anchored = [&](const numerator_shell &shell) {
            const auto &legs = shell.legs;
            auto in_pair = [&](int leg) {
                const bool listed = std::find(legs.begin(), legs.end(), leg) != legs.end();
                return legs.size() == 2 ? listed : !listed;
            };
            if (cover.size() == 3)
                return std::count_if(cover.begin(), cover.end(), in_pair) == 2;
            return in_pair(anchor);
        };
        Id seed = a.integer(0);
        if (count == 5 && !radiation_leg && !spectator && !mixed_vector_indices) {
            ids seed_terms;
            for (const auto &c : inventory.channels)
                if (anchored(c.shell) &&
                    (!physical_pairs || !validation_detail::has_nonpropagator_denominator(a, c.target)))
                    seed_terms.push_back(c.target);
            for (const auto &row : process.diagrams())
                if (std::none_of(row.shells.begin(), row.shells.end(), anchored)) {
                    Id diagram = validation_detail::import_expression(a, row.expression);
                    if (!physical_pairs || !validation_detail::has_nonpropagator_denominator(a, diagram))
                        seed_terms.push_back(diagram);
                }
            seed = validation_detail::validation_inventory(
                       a, process, amp_expression(a, a.add(seed_terms), process.external_masses())).final;
        }
        std::set<Id> masses(a.masses().begin(), a.masses().end());
        ids roots{seed};
        for (const auto &c : inventory.channels) {
            roots.push_back(c.target);
            masses.insert(a.parse(c.shell.mass));
        }
        if (fermions) {
            // A mass can enter through a Yukawa or gauge coupling even when no
            // propagator carries it. It still counts in dimensional homogeneity.
            std::set<Id> active;
            auto visit = [&](auto self, Id x) -> void {
                if (active.insert(x).second)
                    for (Id child : a.node(x).args)
                        self(self, child);
            };
            for (Id x : roots) visit(visit, x);
            Id vector_mass = a.integer(0);
            const auto original_count = masses.size();
            for (const auto &particle : vertices.particles()) {
                if (particle.mass == "0") continue;
                Id m = a.parse(particle.mass);
                if (!active.count(m)) continue;
                masses.insert(m);
                if (particle.spin2 == 2 && vector_mass == a.integer(0))
                    vector_mass = m;
            }
            if (!vectors && vector_mass != a.integer(0) && masses.size() > original_count)
                unit = vector_mass;
        }
        roots.insert(roots.end(), masses.begin(), masses.end());
        parameter_grid points([&](unsigned start) { return model_points(a, vertices, roots, {start}); });
        // These two independent model assignments lie outside the entire training range.
        const auto controls = model_points(a, vertices, roots, {1009});
        const auto final_controls = model_points(a, vertices, roots, {1077});
        if (controls.empty() || final_controls.empty())
            return {};
        std::vector<int> chirality;
        if (fermions) {
            Id source = seed;
            if (count == 4 || radiation_leg || spectator || fermions == 2) {
                const auto first = std::find_if(inventory.channels.begin(), inventory.channels.end(),
                    [&](const cut &c) { return c.supplied && c.target != a.integer(0); });
                if (first == inventory.channels.end()) return {};
                source = first->target;
            }
            const auto weights = external_spin_weights(a, source);
            if (!weights || weights->size() != spins.size()) return {};
            for (std::size_t i = 0; i < spins.size(); ++i)
                if (std::abs((*weights)[i]) != spins[i]) return {};
            chirality = *weights;
        }
        const int pairs = std::accumulate(spins.begin(), spins.end(), 0) / 2;
        if (order.empty()) {
            order.resize(count);
            std::iota(order.begin(), order.end(), 0);
        }
        std::vector<int> degrees, helicities;
        for (int leg : order) {
            degrees.push_back(spins[leg]);
            if (fermions) helicities.push_back(chirality[leg]);
        }
        const int slash_budget = count == 4 && fermions == 4 ? 0 : (fermions || vectors == 3 ? 2 : 1);
        const auto directions = spin_tensors(a, degrees, slash_budget, helicities, order, spectator, mixed_vector_indices);
        std::vector<std::vector<int>> permutations;
        if (vectors == 5) {
            std::vector<int> order(spins.size());
            std::iota(order.begin(), order.end(), 1);
            while (std::next_permutation(order.begin(), order.end())) {
                bool allowed = order[anchor - 1] == anchor;
                for (std::size_t i = 0; allowed && i < order.size(); ++i)
                    allowed = process.particles()[i] == process.particles()[order[i] - 1];
                if (allowed)
                    permutations.push_back(order);
            }
        }
        Id result;
        if (physical_pairs) {
            auto fitted = fit_physical_pairs(a, inventory.channels, seed, directions, masses, unit, pairs,
                                             points, controls, report, radiation_leg, compact_radiation, spectator != 0 || mixed_vector_indices);
            if (!fitted)
                return {};
            result = *fitted;
        } else {
            ids completed{seed};
            for (const auto &c : inventory.channels) {
                auto correction = permutations.empty() ? std::optional<Id>{}
                    : exchange_correction(a, c, seed, inventory.channels, completed, permutations, controls, report);
                if (!correction)
                    correction = pole_correction(a, c, seed, directions, masses, unit, pairs, points, controls,
                                                 count == 4 || vectors != 4, fermions != 0, report);
                if (!correction)
                    return {};
                completed.push_back(*correction);
            }
            result = a.add(completed);
        }
        // Check the full expression on every cut, including zero residues, with
        // parameter assignments and chart samples held out of every fit.
        for (const auto &c : inventory.channels)
            if (!agrees(a, c, result, final_controls, 99357, report))
                return {};
        return result;
    } catch (const residue_unsupported &) {
        return {};
    } catch (const residue_singular &) {
        return {};
    } catch (const std::invalid_argument &) {
        // Models with parameters outside the exact rational charts retain the ordinary completion path.
        return {};
    }
}
} // namespace pole_fit

using namespace pole_fit;

std::optional<Id> massive_local_poles(Algebra &a, const amplitude &process, const model &vertices,
                                      factorization_report &report) {
    if (process.particles().size() == 4 && !vertices.is_feynman()) {
        std::vector<int> colors;
        int fermions = 0, massive_vectors = 0;
        for (const auto &name : process.particles()) {
            const auto &p = vertices.particle(name);
            fermions += p.spin2 == 1;
            massive_vectors += p.spin2 == 2 && p.mass != "0";
            colors.push_back(p.color == 3 && name == p.antiname ? -3 : p.color);
        }
        if (std::any_of(colors.begin(), colors.end(), [](int c) { return std::abs(c) != 1; })) {
            if (fermions != 2 || massive_vectors != 2) return {};
            // Every tree pole at four points has a three-point amplitude on
            // each side. Fit its spin numerator independently in each color
            // tensor of the signed lower products, then restore those tensors.
            auto cuts = validation_detail::validation_inventory(
                a, process, amp_expression("0", process.external_masses()));
            ids targets, terms;
            for (const auto &c : cuts.channels) targets.push_back(c.target);
            const auto basis = decompose_color(a, colors, targets);
            for (std::size_t i = 0; i < basis.tensors.size(); ++i) {
                for (std::size_t j = 0; j < cuts.channels.size(); ++j)
                    cuts.channels[j].target = basis.coefficients[i][j];
                auto coefficient = attempt_cover(a, process, vertices, report, {}, false, {}, &cuts);
                if (!coefficient) return {};
                terms.push_back(a.mul({basis.tensors[i], *coefficient}));
            }
            if (!terms.empty()) return a.add(terms);
            return {};
        }
    }
    return attempt_cover(a, process, vertices, report, {}, false);
}

std::optional<Id> color_radiation_poles(Algebra &a, const amplitude &process, const model &vertices,
        const validation_detail::cut_inventory &original, const std::vector<int> &colors,
        factorization_report &report) {
    if (vertices.is_feynman() || colors.size() != 5) return {};
    std::vector<int> order, spectators;
    int radiation = -1;
    for (std::size_t i = 0; i < colors.size(); ++i) {
        const auto &p = vertices.particle(process.particles()[i]);
        if (p.spin2 == 1) {
            order.push_back(static_cast<int>(i));
            if (p.mass != "0") spectators.push_back(static_cast<int>(i + 1));
        } else if (p.spin2 == 2 && p.mass == "0" && std::abs(colors[i]) > 1) {
            radiation = static_cast<int>(i);
        }
    }
    if (order.size() != 4 || radiation < 0 || spectators.empty()) return {};
    order.push_back(radiation);
    ids targets, terms;
    for (const auto &cut : original.channels) targets.push_back(cut.target);
    const auto basis = decompose_color(a, colors, targets);
    if (basis.tensors.empty()) return {};
    auto cuts = original;
    for (std::size_t i = 0; i < basis.tensors.size(); ++i) {
        for (std::size_t j = 0; j < cuts.channels.size(); ++j)
            cuts.channels[j].target = basis.coefficients[i][j];
        std::optional<Id> coefficient;
        // Use the first physical polarization reference that spans this coefficient.
        // Each successful fit already checks every signed projected cut on fresh charts.
        for (int leg : spectators) {
            coefficient = attempt_cover(a, process, vertices, report, {leg}, true, order, &cuts, 0, false, leg);
            if (coefficient) break;
        }
        if (!coefficient) return {};
        terms.push_back(a.mul({basis.tensors[i], *coefficient}));
    }
    return a.add(terms);
}

std::optional<Id> fermion_radiation_poles(Algebra &a, const amplitude &process, const model &vertices,
                                          factorization_report &report) {
    if (vertices.is_feynman() || process.particles().size() != 5) return {};
    int radiation_leg = 0;
    for (std::size_t i = 0; i < process.particles().size(); ++i) {
        const auto &p = vertices.particle(process.particles()[i]);
        if (p.spin2 == 1) continue;
        if (radiation_leg || p.spin2 != 2 || p.mass != "0") return {};
        radiation_leg = static_cast<int>(i + 1);
    }
    if (!radiation_leg) return {};
    std::vector<int> order;
    for (int i = 1; i <= 5; ++i)
        if (i != radiation_leg) order.push_back(i - 1);
    order.push_back(radiation_leg - 1);
    for (bool compact : {true, false})
        if (auto result = attempt_cover(a, process, vertices, report, {radiation_leg}, true, order,
                                        nullptr, radiation_leg, compact))
            return result;
    return {};
}

std::optional<Id> fermion_vector_polarization_poles(Algebra &a, const amplitude &process,
        const model &vertices, factorization_report &report) {
    if (vertices.is_feynman() || process.particles().size() != 5) return {};
    int first_fermion = 0, fermions = 0;
    for (std::size_t i = 0; i < process.particles().size(); ++i) {
        const auto &p = vertices.particle(process.particles()[i]);
        if (p.spin2 == 1) {
            if (!first_fermion) first_fermion = static_cast<int>(i + 1);
            ++fermions;
        } else if (p.spin2 != 2 || p.mass == "0") {
            return {};
        }
    }
    if (fermions != 2) return {};
    return attempt_cover(a, process, vertices, report, {first_fermion}, true,
                         {}, nullptr, 0, false, 0, true);
}

std::optional<Id> fermion_local_poles(Algebra &a, const amplitude &process, const model &vertices,
                                      factorization_report &report) {
    if (vertices.is_feynman() || process.particles().size() != 5)
        return {};
    std::vector<int> fermions, colored;
    int boson = 0;
    for (std::size_t i = 0; i < process.particles().size(); ++i) {
        const auto &p = vertices.particle(process.particles()[i]);
        const int leg = static_cast<int>(i + 1);
        if (p.spin2 == 1) {
            fermions.push_back(leg);
            if (p.color != 1)
                colored.push_back(leg);
        } else if (p.mass != "0") {
            boson = leg;
        }
    }
    // A pair of fermions supplies two spinor endpoints. On a five-point
    // cut the fitted tensors then carry the declared degrees of the other
    // three legs, including scalars with zero spinor endpoints. Try the
    // smaller star covers first and admit a second compatible simple pole
    // if the lower product requires it.
    if (fermions.size() == 2) {
        int scalar = 0, null_vectors = 0;
        for (std::size_t i = 0; i < process.particles().size(); ++i) {
            const auto &p = vertices.particle(process.particles()[i]);
            if (p.spin2 == 0 && p.mass != "0") scalar = static_cast<int>(i + 1);
            if (p.spin2 == 2 && p.mass == "0") ++null_vectors;
        }
        if (scalar && null_vectors == 2)
            return attempt_cover(a, process, vertices, report, {scalar}, true, {}, nullptr, 0, false, scalar);
    }
    if (fermions.size() == 2 && boson) {
        for (int leg = 1; leg <= 5; ++leg)
            for (bool pairs : {false, true})
                if (auto answer = attempt_cover(a, process, vertices, report, {leg}, pairs))
                    return answer;
        for (int i = 1; i <= 5; ++i)
            for (int j = i + 1; j <= 5; ++j)
                for (int k = j + 1; k <= 5; ++k)
                    if (auto answer = attempt_cover(a, process, vertices, report, {i, j, k}, true))
                        return answer;
        return {};
    }
    if (fermions.size() != 4 || !boson)
        return {};
    // Pivot on the same spin tensors when an input lists the quark pair first
    // or last. Only the enumeration order changes. Every spinor and momentum
    // still carries its original external label and every residue its sign.
    std::vector<int> order(5);
    std::iota(order.begin(), order.end(), 0);
    auto spin_key = [&](int leg) {
        const auto &p = vertices.particle(process.particles()[leg]);
        return std::make_tuple(p.spin2 != 1, std::abs(p.color), p.mass == "0");
    };
    std::stable_sort(order.begin(), order.end(), [&](int l, int r) { return spin_key(l) < spin_key(r); });
    auto try_cover = [&](const std::vector<int> &cover, bool physical_pairs) -> std::optional<Id> {
        if (!std::is_sorted(order.begin(), order.end()))
            if (auto answer = attempt_cover(a, process, vertices, report, cover, physical_pairs, order))
                return answer;
        return attempt_cover(a, process, vertices, report, cover, physical_pairs);
    };
    const auto cuts =
        validation_detail::validation_inventory(a, process, amp_expression("0", process.external_masses()));
    // Four emission cuts sharing the boson cannot occur together in a
    // five-point tree. Their own sewn residues can be lifted simultaneously.
    // In a single-exchange topology only two disjoint hard cuts remain.
    std::set<std::vector<int>> emissions;
    std::vector<std::vector<int>> hard;
    for (const auto &c : cuts.channels) {
        if (!c.supplied || c.target == a.integer(0)) continue;
        const auto &pair = c.shell.legs;
        if (pair.size() != 2) continue;
        if (std::find(pair.begin(), pair.end(), boson) != pair.end())
            emissions.insert(pair);
        else
            hard.push_back(pair);
    }
    const bool single_exchange = emissions.size() == 4 && hard.size() == 2 &&
                                 std::none_of(hard[0].begin(), hard[0].end(), [&](int leg) {
                                     return std::find(hard[1].begin(), hard[1].end(), leg) != hard[1].end();
                                 });
    if (single_exchange)
        if (auto answer = try_cover({boson}, false)) return answer;
    for (const auto &c : cuts.channels) {
        if (!c.supplied || c.shell.legs.size() != 2 || !validation_detail::has_nonpropagator_denominator(a, c.target))
            continue;
        // The three other legs give the maximal collection of mutually
        // intersecting pairs disjoint from the two legs of this cut.
        std::vector<int> opposite;
        for (int leg = 1; leg <= 5; ++leg)
            if (std::find(c.shell.legs.begin(), c.shell.legs.end(), leg) == c.shell.legs.end())
                opposite.push_back(leg);
        if (auto result = try_cover(opposite, true))
            return result;
    }
    std::vector<std::vector<int>> covers;
    if (colored.size() == 2)
        covers.push_back({colored[0], colored[1], boson});
    for (int leg : fermions)
        covers.push_back({leg});
    for (std::size_t i = 0; i < fermions.size(); ++i)
        for (std::size_t j = i + 1; j < fermions.size(); ++j) {
            std::vector<int> triangle{fermions[i], fermions[j], boson};
            if (triangle != covers.front())
                covers.push_back(std::move(triangle));
        }
    for (const auto &cover : covers)
        if (auto result = try_cover(cover, false))
            return result;
    if (!single_exchange)
        if (auto answer = try_cover({boson}, false)) return answer;
    if (auto answer = try_cover({boson}, true)) return answer;
    return {};
}
} // namespace hepcat
