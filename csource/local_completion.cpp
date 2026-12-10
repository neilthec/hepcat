#include "local_completion.hpp"
#include "amplitude.hpp"
#include "chart_scalar.hpp"
#include "generation_plan.hpp"
#include "generation_sew.hpp"
#include "high_energy_chart.hpp"
#include "high_energy_contacts.hpp"
#include "native_fit.hpp"
#include "modular_fit.hpp"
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
constexpr std::size_t max_shapes = 1200;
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
        if (out.size() >= max_shapes)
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

// Omit massless vector exchanges from this seed. Sewing two helicity vertices
// off shell can leave an auxiliary spinor denominator even after summation.
// The corresponding physical residues are reconstructed separately below.
Id seed_from_blocks(Algebra &a, const model &effective, const legs &particles, bool &has_light_exchange) {
    ids terms;
    for (const auto &plan : generation::diagram_plans(effective, particles)) {
        generation::plan kept;
        for (const auto &term : plan.terms) {
            bool light = std::any_of(term.edges.begin(), term.edges.end(), [&](const auto &edge) {
                const auto &particle = effective.particle(edge.particle_a);
                return particle.mass == "0" && particle.spin2 == 2;
            });
            has_light_exchange |= light;
            if (!light) kept.terms.push_back(term);
        }
        if (!kept.terms.empty()) terms.push_back(generation::sew(a, effective, particles, kept, false, true, true));
    }
    return a.add(std::move(terms));
}

std::vector<tensor> polarization_terms(Algebra &a, const std::vector<int> &vectors, int degree) {
    auto terms = shapes(a, vectors, degree);
    if (degree < 2) return terms;
    auto simpler = shapes(a, vectors, degree - 2);
    const int last = static_cast<int>(a.masses().size()) - 1;
    for (int i = 1; i < last; ++i) for (int j = i + 1; j <= last; ++j) {
        // The mass shell of the last leg fixes one remaining scalar product.
        if (i == last - 1 && j == last) continue;
        Id dot = a.call("MomProd", {a.integer(i), a.integer(j)});
        for (const auto &t : simpler) {
            if (terms.size() >= max_shapes) throw residue_unsupported("local polarization basis budget");
            terms.push_back({a.mul({dot, t.value}), t.dimension + 2});
        }
    }
    return terms;
}

struct physical_seed { Id expression, exchanges; };
std::optional<physical_seed> restore_light_poles(Algebra &a, Id seed, const model &vertices,
                                                 const model &lower, const legs &particles,
                                                 const std::vector<std::string> &labels) {
    amplitude block(particles, vertices, lower);
    block.generate_factorization_products(1);
    auto inventory = validation_detail::validation_inventory(a, block, amp_expression(a, seed, labels), false);
    ids roots{inventory.final};
    std::set<Id> masses(a.masses().begin(), a.masses().end());
    for (const auto &cut : inventory.channels) {
        masses.insert(a.parse(cut.shell.mass));
        roots.push_back(cut.target);
    }
    auto controls = pole_fit::model_points(a, vertices, roots, {471}, true);
    if (controls.empty()) return {};
    pole_fit::parameter_grid training([&](unsigned n) { return pole_fit::model_points(a, vertices, roots, {n}); });
    std::vector<int> vectors;
    for (std::size_t j = 0; j < particles.size(); ++j)
        if (vertices.particle(particles[j]).spin2 == 2) vectors.push_back(j + 1);
    Id current = inventory.final;
    ids added;
    factorization_report report;
    for (const auto &cut : inventory.channels) {
        if (cut.shell.mass != "0" || pole_fit::agrees(a, cut, current, controls, 31013, report)) continue;
        std::vector<pole_fit::tensor> basis;
        std::optional<Id> matched;
        for (int degree = vectors.size() % 2; degree <= std::min<int>(4, vectors.size()); degree += 2) {
            for (const auto &t : polarization_terms(a, vectors, degree))
                basis.push_back({t.value, t.dimension - static_cast<int>(vectors.size())});
            if (basis.size() > max_shapes) break;
            matched = pole_fit::pole_correction(a, cut, current, basis, masses, a.masses().front(),
                                                static_cast<int>(vectors.size()), training, controls, true, false, report);
            if (matched) break;
        }
        if (!matched) return {};
        current = a.add({current, *matched});
        added.push_back(*matched);
    }
    return physical_seed{current, a.add(std::move(added))};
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
// Use a prime field to propose rational coefficients. The candidate is checked
// on independent characteristic-zero kinematics before it can become a block.
using linear_fit = fit_detail::modular_system;
using word = linear_fit::word;
using words = std::vector<word>;
using spin_coefficients = std::array<words, 4>;

std::optional<spin_coefficients> fit_spin(const Algebra &a, const ids &roots, const bindings &point,
                                          unsigned offset, bool boundary) {
    const auto columns = roots.size() - 1;
    linear_fit system(columns, 4);
    unsigned stable = 0;
    auto add = [&](const std::vector<Q> &row, std::size_t first, const field &rhs) {
        words values;
        values.reserve(columns + 4);
        for (std::size_t i = first; i < row.size(); ++i)
            values.push_back(linear_fit::field(row[i]));
        for (const auto &v : rhs)
            values.push_back(linear_fit::field(v));
        return system.add_row(std::move(values));
    };
    for (unsigned draw = 0; draw < 3 * columns + 64; ++draw) {
        auto before = system.rank();
        try {
            if (boundary) {
                for (const auto &row : high_energy_chart_rows(a, roots, 4 - static_cast<int>(a.masses().size()),
                                                             offset + draw, point)) {
                    if (!add(row, 1, {row.front(), 0, 0, 0})) return {};
                }
            } else {
                auto values = external_point_components(a, roots, offset + draw, point);
                std::vector<Q> rational;
                for (std::size_t i = 1; i < values.size(); ++i) rational.push_back(values[i][0]);
                if (!add(rational, 0, values.front())) return {};
            }
        } catch (const residue_singular &) {
            continue;
        }
        stable = system.rank() == before ? stable + 1 : 0;
        if (stable >= 6) {
            spin_coefficients result;
            for (std::size_t part = 0; part < 4; ++part) result[part] = system.residues(part);
            return result;
        }
    }
    return {};
}

struct scalar_column {
    Id scalar;
    words values;
};
using scalar_columns = std::vector<scalar_column>;
scalar_columns model_columns(Algebra &a, const ids &weights, Id unit, int dimension,
                             const pole_fit::samples &assignments, const ids &phases) {
    scalar_columns columns;
    for (Id w : weights) {
        Id scalar = a.mul({w, a.pow(unit, dimension)});
        words values;
        unsigned component = 4;
        for (const auto &assignment : assignments) {
            chart_detail::Parameters p(a, 0, assignment);
            auto value = p.value(scalar);
            unsigned part = 0;
            while (part < 4 && value.c[part] == 0) ++part;
            if (part == 4 || (component != 4 && part != component) ||
                std::count_if(value.c.begin(), value.c.end(), [](const Q &x) { return x != 0; }) != 1) break;
            component = part;
            values.push_back(linear_fit::field(value.c[part]));
        }
        if (values.size() == assignments.size() && values.front())
            columns.push_back({a.mul({scalar, a.pow(phases[component], -1)}), std::move(values)});
    }
    std::stable_sort(columns.begin(), columns.end(), [&](const auto &l, const auto &r) {
        return a.cost(l.scalar) < a.cost(r.scalar);
    });
    return columns;
}

std::optional<Id> scalar_coefficient(Algebra &a, const scalar_columns &columns, const words &target) {
    const auto mul = linear_fit::product;
    auto sub = [](word x, word y) { return x >= y ? x - y : x + (linear_fit::prime - y); };
    for (const auto &col : columns) {
        word ratio = mul(target.front(), linear_fit::inverse(col.values.front()));
        if (std::equal(col.values.begin(), col.values.end(), target.begin(),
                       [&](word x, word y) { return mul(x, ratio) == y; }))
            if (auto q = linear_fit::reconstruct(ratio)) return a.mul({a.exact(*q), col.scalar});
    }
    // Search sparse two-weight combinations before the general fit. A shared
    // spin tensor can carry contributions from different exchanged particles.
    for (std::size_t i = 0; i < columns.size(); ++i) {
        const auto &x = columns[i].values;
        for (std::size_t j = 0; j < i; ++j) {
            const auto &y = columns[j].values;
            std::size_t b = 1;
            word det = 0;
            for (; b < x.size(); ++b) {
                det = sub(mul(x[0], y[b]), mul(x[b], y[0]));
                if (det) break;
            }
            if (!det) continue;
            const word inv = linear_fit::inverse(det);
            const word u = mul(sub(mul(target[0], y[b]), mul(target[b], y[0])), inv);
            const word v = mul(sub(mul(x[0], target[b]), mul(x[b], target[0])), inv);
            std::size_t k = 0;
            while (k < x.size() && sub(target[k], mul(u, x[k])) == mul(v, y[k])) ++k;
            if (k == x.size()) {
                auto left = linear_fit::reconstruct(u), right = linear_fit::reconstruct(v);
                if (left && right)
                    return a.add({a.mul({a.exact(*left), columns[i].scalar}),
                                  a.mul({a.exact(*right), columns[j].scalar})});
            }
        }
    }
    linear_fit system(columns.size());
    for (std::size_t k = 0; k < target.size(); ++k) {
        words row;
        for (const auto &column : columns) row.push_back(column.values[k]);
        row.push_back(target[k]);
        if (!system.add_row(std::move(row))) return {};
    }
    if (system.rank() + 2 > target.size()) return {};
    auto coefficients = system.solution();
    if (!coefficients) return {};
    ids terms;
    for (std::size_t i = 0; i < columns.size(); ++i)
        if ((*coefficients)[i]) terms.push_back(a.mul({a.exact((*coefficients)[i]), columns[i].scalar}));
    return a.add(std::move(terms));
}

std::optional<Id> fit(Algebra &a, const model &theory, const legs &particles, Id seed, Id target,
                      bool boundary, std::size_t workers) {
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
    const ids phases{one, r2, ii, a.mul({r2, ii})};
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
    pole_fit::parameter_grid grid([&](unsigned index) {
        return pole_fit::model_points(a, theory, {seed, target}, {215 + 17 * index});
    });
    const auto limit = std::clamp<std::size_t>(2 * weights.size() + 3, training.size(), 128);
    const Id spin_target = a.mul({deficit, a.pow(phase, -1)});
    std::vector<tensor> basis;
    for (int degree = vectors.size() % 2; degree <= static_cast<int>(vectors.size()); degree += 2) {
        auto added = polarization_terms(a, vectors, degree);
        basis.insert(basis.end(), added.begin(), added.end());
        if (basis.empty() || basis.size() > max_shapes) return {};
        // Off-shell extensions need not respect permutations separately. Keep
        // the ordered tensor directions until the fitted sum has been verified.
        auto try_basis = [&]() -> std::optional<Id> {
            ids roots{spin_target};
            for (const auto &t : basis) roots.push_back(t.value);
            auto first = fit_spin(a, roots, training.front(), 22501, boundary);
            if (!first) return {};
            std::vector<tensor> active;
            spin_coefficients selected;
            roots = {spin_target};
            for (std::size_t i = 0; i < basis.size(); ++i) {
                if (std::none_of(first->begin(), first->end(), [i](const auto &w) { return w[i]; })) continue;
                active.push_back(basis[i]);
                roots.push_back(basis[i].value);
                for (unsigned k = 0; k < 4; ++k) selected[k].push_back((*first)[k][i]);
            }
            std::vector<spin_coefficients> fitted{std::move(selected)};
            auto batch = training;
            while (true) {
                // The arena, roots and assignments are read-only here. Each worker
                // builds and discards its own chart and elimination workspace.
                const auto offset = fitted.size(), remaining = batch.size() - offset;
                std::vector<std::optional<spin_coefficients>> rows(remaining);
                const auto nworkers = std::min(std::max<std::size_t>(1, workers), remaining);
                fit_detail::parallel_indices(remaining, nworkers, [&](std::size_t j) {
                    rows[j] = fit_spin(a, roots, batch[offset + j], 22501 + 403 * (offset + j), boundary);
                });
                for (auto &row : rows) {
                    if (!row) return {};
                    fitted.push_back(std::move(*row));
                }
                std::map<int, scalar_columns> cache;
                ids terms;
                bool complete = true;
                for (std::size_t i = 0; complete && i < active.size(); ++i) {
                    int dim = 4 - static_cast<int>(particles.size()) - active[i].dimension;
                    for (unsigned k = 0; complete && k < 4; ++k) {
                        words values;
                        for (const auto &f : fitted) values.push_back(f[k][i]);
                        if (std::none_of(values.begin(), values.end(), [](word v) { return v; })) continue;
                        if (!cache.count(dim)) cache.emplace(dim, model_columns(a, weights, unit, dim, batch, phases));
                        auto weight = scalar_coefficient(a, cache.at(dim), values);
                        complete = weight.has_value();
                        if (weight) terms.push_back(a.mul({phase, phases[k], *weight, active[i].value}));
                    }
                }
                if (complete) {
                    Id local = a.add(std::move(terms)), trial = a.add({seed, local});
                    if (high_energy_local(a, local)) {
                        if (!boundary && same(a, trial, target, controls, 37419)) return local;
                        if (boundary) {
                            for (unsigned draw = 0; draw < 16; ++draw) {
                                try {
                                    if (high_energy_validate_chart(a, trial, 4 - static_cast<int>(particles.size()),
                                                                   37419 + draw, controls.front(), 1).passes)
                                        return local;
                                    break;
                                } catch (const residue_singular &) {}
                            }
                        }
                    }
                }
                if (batch.size() >= limit) return {};
                auto next = std::min(limit, 2 * batch.size() + 3);
                while (batch.size() < next) batch.push_back(grid[batch.size() - training.size()]);
            }
        };
        if (auto result = try_basis()) return result;
    }
    return {};
}

bool supported(const model &m, const legs &p) {
    return std::all_of(p.begin(), p.end(), [&](const auto &l) {
        const auto &v = m.particle(l);
        return v.color == 1 && v.mass != "0" && (v.spin2 == 0 || v.spin2 == 2);
    });
}
// A denominator-free final correction cannot change a simple-pole residue.
// Reject an incomplete embedding before solving a much larger boundary system.
bool seed_has_residues(Algebra &a, const model &vertices, const model &lower, const legs &p,
                       Id seed, const std::vector<std::string> &labels, std::size_t workers) {
    amplitude probe(p, vertices, lower);
    probe.generate_factorization_products(workers);
    auto inventory = validation_detail::validation_inventory(a, probe, amp_expression(a, seed, labels), false);
    ids roots{inventory.final};
    for (const auto &cut : inventory.channels) roots.push_back(cut.target);
    auto points = pole_fit::model_points(a, vertices, roots, {857});
    if (points.empty()) return false;
    // A failed exact draw rules out this seed. Full independent original-cut
    // checks and the high-energy test follow acceptance of the final candidate.
    for (const auto &cut : inventory.channels) {
        bool tested = false;
        for (unsigned retry = 0; retry < 16 && !tested; ++retry) {
            try {
                auto values = residue_components(a, cut.shell, {inventory.final, cut.target}, 88791 + retry,
                                                 points.front());
                if (values[0] != values[1]) return false;
                tested = true;
            } catch (const residue_singular &) {}
        }
        if (!tested) return false;
    }
    return true;
}

std::optional<amp_expression> prepare_stage(const model &vertices, const model &lower, const model &effective,
                                            const legs &p, bool final, std::size_t workers) {
    Algebra a(&effective.algebra());
    std::vector<std::string> labels;
    ids masses;
    for (auto &l : p) {
        labels.push_back(vertices.particle(l).mass);
        masses.push_back(a.parse(labels.back()));
    }
    a.setKinematics(masses, {});
    bool has_light = false;
    Id seed = seed_from_blocks(a, effective, p, has_light), pole_terms = a.integer(0);
    if (has_light) {
        auto restored = restore_light_poles(a, seed, vertices, lower, p, labels);
        if (!restored) return {};
        seed = restored->expression;
        pole_terms = restored->exchanges;
    }
    if (final && !seed_has_residues(a, vertices, lower, p, seed, labels, workers)) return {};
    Id target = final ? a.integer(0) : validation_detail::import_expression(a, lower.retrieve_amplitude(p));
    auto correction = fit(a, vertices, p, seed, target, final, workers);
    if (!correction) return {};
    return amp_expression(a, a.add({final ? seed : pole_terms, *correction}), labels);
}
} // namespace

std::optional<amp_expression> local_completion_detail::lower_block(const model &vertices, const model &lower,
                                                                  const model &effective, const legs &particles,
                                                                  std::size_t workers) {
    if (vertices.is_feynman() || lower.is_feynman() || effective.is_feynman() ||
        particles.size() < 4 || particles.size() > 5 || !supported(vertices, particles))
        return {};
    return prepare_stage(vertices, lower, effective, particles, false, workers);
}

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
    try {
        for (auto &entry : needed) {
            auto local = local_completion_detail::lower_block(vertices, lower, effective, entry.second, workers);
            if (!local)
                return {};
            if (local->leaf_count() != 1 || local->str() != "0")
                effective = add_local_remainder(effective, entry.second, *local);
        }
        auto candidate = prepare_stage(vertices, lower, effective, external, true, workers);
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
