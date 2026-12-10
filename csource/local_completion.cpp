#include "local_completion.hpp"
#include "amplitude.hpp"
#include "chart_scalar.hpp"
#include "generation_plan.hpp"
#include "generation_sew.hpp"
#include "high_energy_chart.hpp"
#include "high_energy_contacts.hpp"
#include "native_fit.hpp"
#include "pole_fit.hpp"
#include <algorithm>
#include <set>
#include <map>

namespace hepcat {
namespace {
using ids = std::vector<Id>;
using legs = std::vector<std::string>;
using Q = mpq_class;
using field = std::array<Q, 4>;
using bindings = pole_fit::bindings;
struct tensor {
    Id value;
    int dimension;
};

// Each external massive vector supplies a coherent angle and square spinor.
// Pair two vectors by <ij>[ij], or contract one with momentum <iki].
// These parity-even directions contain no internal-shell assumptions.
std::vector<tensor> shapes(Algebra &a, const std::vector<int> &vectors, int singles) {
    const auto n = static_cast<int>(a.masses().size());
    auto end = [&](int leg, const char *kind) {
        return a.call("Spinor", {a.atom("\"Spin\""), a.atom(kind), a.integer(leg)});
    };
    auto pair = [&](int i, int j, const char *kind) {
        return a.call("SpinorChain", {end(i, kind), end(j, kind)});
    };
    std::vector<tensor> out;
    std::vector<Id> factors;
    auto build = [&](auto &&self, std::vector<int> free, int remaining) -> void {
        if (out.size() > 160)
            throw residue_unsupported("local polarization basis budget");
        if (free.empty()) {
            if (remaining == 0)
                out.push_back({a.mul(factors), static_cast<int>(vectors.size()) + singles});
            return;
        }
        const int i = free.front();
        free.erase(free.begin());
        if (remaining <= static_cast<int>(free.size()) - 1) {
            for (std::size_t k = 0; k < free.size(); ++k) {
                const int j = free[k];
                auto other = free;
                other.erase(other.begin() + k);
                factors.push_back(a.mul({pair(i, j, "\"Angle\""), pair(i, j, "\"Square\"")}));
                self(self, std::move(other), remaining);
                factors.pop_back();
            }
        }
        if (remaining > 0) {
            // One independent momentum is eliminated by conservation and p_i by transversality.
            int omit = i == n ? n - 1 : n;
            for (int j = 1; j <= n; ++j)
                if (j != i && j != omit) {
                    factors.push_back(
                        a.call("SpinorChain",
                               {end(i, "\"Angle\""), a.call("Mom", {a.integer(j)}), end(i, "\"Square\"")}));
                    self(self, free, remaining - 1);
                    factors.pop_back();
                }
        }
    };
    build(build, vectors, singles);
    return out;
}

Id seed_from_blocks(Algebra &a, const model &effective, const legs &particles) {
    std::vector<Id> terms;
    for (const auto &plan : generation::diagram_plans(effective, particles))
        terms.push_back(generation::sew(a, effective, particles, plan, false, true, true));
    return a.add(std::move(terms));
}

bool same(Algebra &a, Id lhs, Id rhs, const pole_fit::samples &points, unsigned offset) {
    if (lhs == rhs)
        return true;
    for (std::size_t j = 0; j < points.size(); ++j)
        for (unsigned k = 0; k < 2; ++k) {
            unsigned attempt = 0;
            for (;; ++attempt) {
                try {
                    if (!equal_at_external_point(a, {{lhs, rhs}}, offset + 128 * (2 * j + k) + attempt,
                                                 points[j]))
                        return false;
                    break;
                } catch (const residue_singular &) {
                    if (attempt >= 31)
                        throw;
                }
            }
        }
    return !points.empty();
}

// For each model assignment determine the signed coefficient of each tensor
// before fitting its dependence on masses and couplings. This avoids forming
// a much larger system on all tensor / scalar pairs simultaneously.
using coefficients = std::vector<field>;
std::optional<coefficients> fit_spin(Algebra &a, const ids &roots, const bindings &point, unsigned offset,
                                     bool boundary) {
    const auto columns = roots.size() - 1;
    std::vector<fit_detail::sparse_system> systems(4, fit_detail::sparse_system(columns));
    auto add = [&](const std::vector<Q> &row, const field &rhs) {
        for (std::size_t k = 0; k < 4; ++k)
            if (!systems[k].add(row, 0, rhs[k]))
                return false;
        return true;
    };
    std::size_t stable = 0, rank = 0;
    for (unsigned draw = 0; draw < 3 * columns + 32; ++draw) {
        try {
            if (boundary) {
                // Polarization tensors are rational on the chart. Separating the
                // target's four field components also works for sqrt(2) couplings.
                for (auto row : high_energy_chart_rows(a, roots, 4 - static_cast<int>(a.masses().size()),
                                                       offset + draw, point)) {
                    field rhs{};
                    rhs[0] = row.front();
                    if (!add(std::vector<Q>(row.begin() + 1, row.end()), rhs))
                        return {};
                }
            } else {
                auto values = external_point_components(a, roots, offset + draw, point);
                std::vector<Q> row;
                for (std::size_t i = 1; i < values.size(); ++i)
                    row.push_back(values[i][0]);
                if (!add(row, values.front()))
                    return {};
            }
        } catch (const residue_singular &) {
            continue;
        }
        auto next = systems[0].rank();
        stable = next == rank ? stable + 1 : 0;
        rank = next;
        if (stable >= 6 && (rank == columns || draw >= columns + 6)) {
            coefficients result(columns);
            for (std::size_t k = 0; k < 4; ++k) {
                auto q = systems[k].solution();
                for (std::size_t i = 0; i < columns; ++i)
                    result[i][k] = q[i];
            }
            return result;
        }
    }
    return {};
}

std::optional<Id> scalar_coefficient(Algebra &a, const ids &weights, Id unit, int dimension,
                                     const pole_fit::samples &training, const std::vector<Q> &target,
                                     Id phase) {
    using column = std::pair<Id, std::vector<Q>>;
    std::vector<column> columns;
    const Id r2 = a.parse("Power[2,Rational[1,2]]"), ii = a.atom("I");
    const Id phases[]{a.integer(1), r2, ii, a.mul({r2, ii})};
    for (Id w : weights) {
        Id scalar = a.mul({w, a.pow(unit, dimension)});
        unsigned component = 4;
        std::vector<Q> values;
        for (const auto &assignment : training) {
            chart_detail::Parameters p(a, 0, assignment);
            const auto value = p.value(scalar);
            unsigned t = 0;
            while (t < 4 && value.c[t] == 0)
                ++t;
            if (t == 4 || (component != 4 && t != component))
                break;
            component = t;
            values.push_back(value.c[t]);
        }
        if (values.size() != training.size())
            continue;
        const Q ratio = target.front() / values.front();
        const Id normalized = a.mul({scalar, phase, a.pow(phases[component], -1)});
        std::size_t i = 0;
        while (i < values.size() && target[i] == ratio * values[i])
            ++i;
        if (i == values.size())
            return a.mul({a.exact(ratio), normalized});
        columns.emplace_back(normalized, std::move(values));
    }
    // A local tensor can receive contributions from more than one propagated
    // species. Fit the coefficients over independently varied model inputs.
    std::stable_sort(columns.begin(), columns.end(),
                     [&](const auto &l, const auto &r) { return a.cost(l.first) < a.cost(r.first); });
    for (std::size_t i = 0; i < columns.size(); ++i)
        for (std::size_t j = 0; j < i; ++j) {
            const auto &x = columns[i].second;
            const auto &y = columns[j].second;
            std::size_t b = 1;
            while (b < x.size() && x[0] * y[b] == x[b] * y[0])
                ++b;
            if (b == x.size())
                continue;
            const Q det = x[0] * y[b] - x[b] * y[0];
            const Q u = (target[0] * y[b] - target[b] * y[0]) / det;
            const Q v = (x[0] * target[b] - x[b] * target[0]) / det;
            std::size_t k = 0;
            while (k < x.size() && u * x[k] + v * y[k] == target[k])
                ++k;
            if (k == x.size())
                return a.add({a.mul({a.exact(u), columns[i].first}), a.mul({a.exact(v), columns[j].first})});
        }
    fit_detail::sparse_system system(columns.size());
    for (std::size_t k = 0; k < training.size(); ++k) {
        std::vector<Q> row;
        for (auto &col : columns)
            row.push_back(col.second[k]);
        if (!system.add(row, 0, target[k]))
            return {};
    }
    // Insist on a solution tested at more parameter assignments than its rank.
    if (system.rank() + 2 > training.size())
        return {};
    ids terms;
    auto q = system.solution();
    for (std::size_t i = 0; i < q.size(); ++i)
        if (q[i] != 0)
            terms.push_back(a.mul({a.exact(q[i]), columns[i].first}));
    return a.add(std::move(terms));
}

std::optional<Id> fit(Algebra &a, const model &theory, const legs &particles, Id seed, Id target,
                      bool boundary) {
    Id zero = a.integer(0), one = a.integer(1);
    const Id deficit = a.add({target, a.mul({a.integer(-1), seed})});
    auto training = pole_fit::model_points(a, theory, {seed, target}, {17, 29, 103});
    auto controls = pole_fit::model_points(a, theory, {seed, target}, {551}, true);
    if (training.empty() || controls.empty())
        return {};
    if (!boundary && same(a, seed, target, controls, 50123))
        return zero;
    std::vector<int> vectors;
    for (std::size_t i = 0; i < particles.size(); ++i)
        if (theory.particle(particles[i]).spin2 == 2)
            vectors.push_back(i + 1);
    std::set<Id> mass;
    for (auto &p : theory.particles())
        if (p.mass != "0")
            mass.insert(a.parse(p.mass));
    Id unit = a.masses().at(vectors.empty() ? 0 : vectors.front() - 1);
    auto weights = pole_fit::local_scalar_weights(a, seed, target, mass, unit);
    if (weights.empty())
        return {};
    // Account for possible transport of Dirac factors across vector lines.
    std::set<Id> seen(weights.begin(), weights.end());
    auto original = weights;
    std::set<Id> active(a.masses().begin(), a.masses().end());
    for (Id other : active)
        if (other != unit && other != zero)
            for (int e : {-2, 2, -4, 4, -1, 1})
                for (Id w : original) {
                    auto x = a.mul({w, a.pow(other, e), a.pow(unit, -e)});
                    if (seen.insert(x).second)
                        weights.push_back(x);
                }
    const Id r2 = a.parse("Power[2,Rational[1,2]]"), ii = a.atom("I");
    const Id phases[]{one, r2, ii, a.mul({r2, ii})};
    // A fixed-angle bound is applied separately to the real field components.
    Id phase = one;
    if (boundary) {
        for (unsigned s = 0; s < 32; ++s)
            try {
                auto val = external_point_components(a, {seed}, 7781 + s, training.front()).front();
                unsigned nonzero = 0;
                for (unsigned k = 0; k < 4; ++k)
                    if (val[k]) {
                        ++nonzero;
                        phase = phases[k];
                    }
                if (nonzero > 1)
                    return {};
                if (nonzero)
                    break;
            } catch (const residue_singular &) {
            }
    }
    std::vector<tensor> basis;
    for (int degree = vectors.size() % 2; degree <= static_cast<int>(vectors.size()); degree += 2) {
        auto more = shapes(a, vectors, degree);
        if (degree >= 2) {
            auto simpler = shapes(a, vectors, degree - 2);
            const int last = static_cast<int>(particles.size()) - 1;
            for (int i = 1; i < last; ++i)
                for (int j = i + 1; j <= last; ++j) {
                    // The shell of the last leg fixes one scalar product among the others.
                    if (i == last - 1 && j == last)
                        continue;
                    Id dot = a.call("MomProd", {a.integer(i), a.integer(j)});
                    for (auto &t : simpler)
                        more.push_back({a.mul({dot, t.value}), t.dimension + 2});
                }
        }
        basis.insert(basis.end(), more.begin(), more.end());
        if (basis.empty() || basis.size() > 160)
            return {};
        ids roots{a.mul({deficit, a.pow(phase, -1)})};
        for (auto &t : basis)
            roots.push_back(t.value);
        std::vector<coefficients> fitted;
        for (auto &p : training) {
            auto row = fit_spin(a, roots, p, 19531, boundary);
            if (!row)
                break;
            fitted.push_back(std::move(*row));
        }
        if (fitted.size() != training.size())
            continue;
        ids terms;
        bool found = true;
        for (std::size_t i = 0; i < basis.size() && found; ++i)
            for (std::size_t k = 0; k < 4 && found; ++k) {
                bool nonzero =
                    std::any_of(fitted.begin(), fitted.end(), [&](const auto &f) { return f[i][k] != 0; });
                if (!nonzero)
                    continue;
                std::vector<Q> coefficients;
                for (auto &f : fitted)
                    coefficients.push_back(f[i][k]);
                auto w = scalar_coefficient(a, weights, unit,
                                            4 - static_cast<int>(particles.size()) - basis[i].dimension,
                                            training, coefficients, a.mul({phase, phases[k]}));
                found = w.has_value();
                if (w)
                    terms.push_back(a.mul({*w, basis[i].value}));
            }
        if (!found)
            continue;
        Id local = a.add(std::move(terms));
        if (!high_energy_local(a, local))
            continue;
        if (!boundary && !same(a, a.add({local, seed}), target, controls, 37419))
            continue;
        return local;
    }
    return {};
}

bool supported(const model &m, const legs &p) {
    return std::all_of(p.begin(), p.end(), [&](const auto &l) {
        const auto &v = m.particle(l);
        return v.color == 1 && v.mass != "0" && (v.spin2 == 0 || v.spin2 == 2);
    });
}
} // namespace

std::optional<amp_expression> reconstruct_local_blocks(amplitude &process, const model &vertices,
                                                       const model &lower, std::size_t workers) {
    const auto &external = process.particles();
    if (external.size() != 6 || vertices.is_feynman() || lower.is_feynman() || !supported(vertices, external))
        return {};
    std::set<std::pair<std::size_t, legs>> needed;
    auto collect = [&](auto &&self, const legs &p) -> void {
        for (const auto &plan : generation::channel_plans(lower, p))
            for (const auto &term : plan.terms)
                for (const auto &node : term.vertices) {
                    const auto &sub = lower.vertices()[node.row].legs;
                    if (sub.size() >= 4 && sub.size() < p.size() && supported(vertices, sub) &&
                        needed.emplace(sub.size(), sub).second)
                        self(self, sub);
                }
    };
    collect(collect, external);
    model effective = vertices;
    auto stage = [&](const legs &p, bool final) -> std::optional<amp_expression> {
        Algebra a(&effective.algebra());
        std::vector<std::string> labels;
        ids masses;
        for (auto &l : p) {
            labels.push_back(vertices.particle(l).mass);
            masses.push_back(a.parse(labels.back()));
        }
        a.setKinematics(masses, {});
        Id seed = seed_from_blocks(a, effective, p), target = a.integer(0);
        if (!final)
            target = validation_detail::import_expression(a, lower.retrieve_amplitude(p));
        auto correction = fit(a, vertices, p, seed, target, final);
        if (!correction)
            return {};
        return amp_expression(a, final ? a.add({seed, *correction}) : *correction, labels);
    };
    try {
        for (auto &entry : needed) {
            auto local = stage(entry.second, false);
            if (!local)
                return {};
            if (local->leaf_count() != 1 || local->str() != "0")
                effective = add_local_remainder(effective, entry.second, *local);
        }
        auto candidate = stage(external, true);
        if (!candidate)
            return {};
        // The fitted lower remainders were sampled off every internal shell.
        // Validate the final candidate on the ORIGINAL model's signed cuts.
        process.generate_factorization_products(workers);
        Algebra a;
        ids masses;
        for (auto &m : process.external_masses())
            masses.push_back(a.parse(m));
        a.setKinematics(masses, {});
        auto inv = validation_detail::validation_inventory(a, process, *candidate);
        ids roots{inv.final};
        std::vector<numerator_shell> allowed;
        for (auto &c : inv.channels) {
            roots.push_back(c.target);
            allowed.push_back(c.shell);
        }
        if (!validation_detail::nonphysical_factors(a, inv.final, allowed).empty())
            return {};
        auto points = pole_fit::model_points(a, vertices, roots, {1071}, true);
        if (points.empty())
            return {};
        factorization_report report;
        for (auto &c : inv.channels)
            if (!pole_fit::agrees(a, c, inv.final, points, 42117, report))
                return {};
        for (auto &p : points) {
            unsigned s = 0;
            for (;; ++s)
                try {
                    if (!high_energy_validate_chart(a, inv.final, 4 - static_cast<int>(external.size()),
                                                    63117 + s, p)
                             .passes)
                        return {};
                    break;
                } catch (const residue_singular &) {
                    if (s == 31)
                        return {};
                }
        }
        return candidate;
    } catch (const residue_unsupported &) {
        return {};
    } catch (const residue_singular &) {
        return {};
    }
}
} // namespace hepcat
