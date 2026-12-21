#include "ordered_residues.hpp"
#include "ordered_retained.hpp"
#include "continuations.hpp"
#include "pole_fit.hpp"
#include "color_basis.hpp"
#include "high_energy_chart.hpp"
#include <algorithm>
#include <numeric>
#include <tuple>

namespace hepcat {
using namespace pole_fit;
namespace {
// The ordered ansatz can be incomplete. Bound its memory use and report
// exhaustion rather than publishing a partial reconstruction.
constexpr std::size_t column_limit = 4096;
// A massive vector of coherent spin is represented by |i>[i|. Contract its
// two endpoints either with another polarization or with an external momentum.
// All such external spinors are fixed under the coherent transverse shift.
std::vector<tensor> polarization_numerators(Algebra &a, std::vector<int> vectors, int budget) {
    const int n = a.masses().size();
    const auto spin = [&](int i, bool angle) {
        return a.call("Spinor", {a.atom("\"Spin\""), a.atom(angle ? "\"Angle\"" : "\"Square\""), a.integer(i)});
    };
    const auto bracket = [&](int i, int j, bool angle) {
        return a.call("SpinorChain", {spin(i, angle), spin(j, angle)});
    };
    ids factors;
    std::vector<tensor> result;
    auto dots = [&](auto self, int start, int degree) -> void {
        if (result.size() >= column_limit)
            throw residue_unsupported("ordered polarization numerator budget exhausted");
        result.push_back({a.mul(factors), degree});
        if (degree + 2 > budget)
            return;
        for (int i = 1; i < n; ++i)
            for (int j = i + 1; j < n; ++j) {
                const int label = i * n + j;
                if (label < start)
                    continue;
                factors.push_back(a.call("MomProd", {a.integer(i), a.integer(j)}));
                self(self, label, degree + 2);
                factors.pop_back();
            }
    };
    auto build = [&](auto self, const std::vector<int> &legs, int degree) -> void {
        if (legs.empty()) {
            dots(dots, 0, degree);
            return;
        }
        const int i = legs.front();
        std::vector<int> rest(legs.begin() + 1, legs.end());
        for (std::size_t k = 0; k < rest.size(); ++k) {
            const int j = rest[k];
            auto left = rest;
            left.erase(left.begin() + k);
            factors.push_back(a.mul({bracket(i, j, true), bracket(i, j, false)}));
            self(self, left, degree);
            factors.pop_back();
        }
        if (degree >= budget)
            return;
        // Drop p_i and eliminate one more momentum by conservation.
        const int omit = i == n ? n - 1 : n;
        for (int j = 1; j <= n; ++j)
            if (j != i && j != omit) {
                factors.push_back(
                    a.call("SpinorChain", {spin(i, true), a.call("Mom", {a.integer(j)}), spin(i, false)}));
                self(self, rest, degree + 1);
                factors.pop_back();
            }
    };
    build(build, vectors, 0);
    return result;
}

// Two tree splits can occur in one term if one of their four intersections
// is empty. Different exchanged species on the same split are alternatives.
bool compatible_splits(const numerator_shell &left, const numerator_shell &right, int n) {
    unsigned regions = 0;
    for (int i = 1; i <= n; ++i) {
        const bool l = std::find(left.legs.begin(), left.legs.end(), i) != left.legs.end();
        const bool r = std::find(right.legs.begin(), right.legs.end(), i) != right.legs.end();
        regions |= 1u << (2 * l + r);
    }
    return regions != 15 && regions != 9 && regions != 6;
}

// On a two-null-particle cut, each chiral bracket is a physical pole on one
// branch. Enumerate rational monomials using the little-group weights and
// the canonical dimension 4-n. All denominators use unmatched channels.
std::vector<tensor> chiral_basis(Algebra &a, const std::vector<cut> &cuts, std::size_t current,
                                 const std::vector<bool> &active, const std::vector<int> &weights,
                                 int spinor_pairs) {
    const int n = weights.size(), dimension = 4 - n;
    std::vector<tensor> basis;
    std::size_t visits = 0;
    const auto count = [&] {
        if (++visits > 64 * column_limit)
            throw residue_unsupported("chiral monomial search budget exhausted");
    };
    const int total = std::accumulate(weights.begin(), weights.end(), 0);
    for (int chirality : {1, -1}) {
        if (total != 2 * chirality * dimension)
            continue;
        std::vector<int> degrees;
        int shift_degree = 0;
        for (int w : weights) {
            degrees.push_back(chirality * w);
            if (chirality * w < 0)
                shift_degree += chirality * w;
        }
        if (shift_degree >= 0)
            continue;
        auto bracket = [&](int i, int j) {
            auto spin = [&](int leg) {
                return a.call("Spinor",
                              {a.atom("\"Helicity\""), a.atom(chirality == 1 ? "\"Angle\"" : "\"Square\""),
                               a.integer(leg + 1)});
            };
            return a.call("SpinorChain", {spin(i), spin(j)});
        };
        ids factors;
        std::set<std::pair<int, int>> denominators;
        auto numerator = [&](auto self, int i, int next) -> void {
            count();
            while (i < n && !degrees[i]) {
                ++i;
                next = i + 1;
            }
            if (i == n) {
                if (basis.size() >= column_limit)
                    throw residue_unsupported("chiral numerator basis budget exhausted");
                basis.push_back({a.mul({cuts[current].propagator, a.mul(factors)}), 6 - n - spinor_pairs});
                return;
            }
            for (int j = next; j < n; ++j) {
                if (!degrees[j] || denominators.count({i, j}))
                    continue;
                --degrees[i];
                --degrees[j];
                factors.push_back(bracket(i, j));
                self(self, i, j);
                factors.pop_back();
                ++degrees[i];
                ++degrees[j];
            }
        };
        auto choose = [&](auto self, std::size_t pos) -> void {
            count();
            const auto &ls = cuts[pos].shell.legs;
            if (ls.size() != 2 || cuts[pos].shell.mass != "0")
                return;
            const int x = ls[0] - 1, y = ls[1] - 1;
            ++degrees[x];
            ++degrees[y];
            denominators.emplace(x, y);
            factors.push_back(a.pow(bracket(x, y), -1));
            if (std::all_of(degrees.begin(), degrees.end(), [](int w) { return w >= 0; }))
                numerator(numerator, 0, 1);
            for (std::size_t i = pos + 1; i < cuts.size(); ++i)
                if (active[i])
                    self(self, i);
            factors.pop_back();
            denominators.erase({x, y});
            --degrees[x];
            --degrees[y];
        };
        choose(choose, current);
    }
    return basis;
}

// A null polarization can use the other external leg of a physical pole as
// its reference. For a spectator s, [k|s|k> is proportional to
// (p_s+p_k)^2-m_s^2. Only make this change when the actual cut exists.
struct reference_chart {
    int spectator = 0;
    std::vector<std::size_t> poles;
    ids sandwiches;
};
std::vector<reference_chart> physical_references(Algebra &a, const std::vector<cut> &cuts,
                                                 const std::vector<int> &vectors) {
    std::vector<reference_chart> charts;
    for (int s = 1; s <= static_cast<int>(a.masses().size()); ++s) {
        reference_chart chart;
        chart.spectator = s;
        for (int k : vectors) {
            if (a.masses()[k - 1] != a.integer(0))
                continue;
            if (s == k) {
                chart.poles.clear();
                break;
            }
            std::vector<int> legs{std::min(k, s), std::max(k, s)};
            auto it = std::find_if(cuts.begin(), cuts.end(), [&](const cut &c) {
                return c.supplied && c.shell.legs == legs && a.parse(c.shell.mass) == a.masses()[s - 1];
            });
            if (it == cuts.end()) {
                chart.poles.clear();
                break;
            }
            chart.poles.push_back(it - cuts.begin());
            auto spin = [&](const char *type) {
                return a.call("Spinor", {a.atom("\"Helicity\""), a.atom(type), a.integer(k)});
            };
            chart.sandwiches.push_back(
                a.call("SpinorChain", {spin("\"Square\""), a.call("Mom", {a.integer(s)}), spin("\"Angle\"")}));
        }
        if (!chart.poles.empty())
            charts.push_back(std::move(chart));
    }
    return charts;
}
enum class vector_basis { unrestricted, mixed_with_reference, mixed, polarized_pairs, opposite_null_references };
using tensor_cache = std::map<std::tuple<int, int, bool, int, bool>, std::vector<tensor>>;

Id match_order(Algebra &a, const std::vector<cut> &channels, int n, const std::vector<int> &spins,
               const std::vector<int> &vectors, const std::vector<int> &helicities, const std::set<Id> &masses,
               Id unit, parameter_grid &points, const samples &controls, const samples &audit,
               tensor_cache &tensors, factorization_report &report, vector_basis mode, int first_slot,
               const ordered_spin_factor *spin_factor = nullptr) {
    const bool fermions = std::find(spins.begin(), spins.end(), 1) != spins.end();
    const int spinor_pairs = std::accumulate(spins.begin(), spins.end(), 0) / 2;
    std::vector<int> leg_order(n);
    std::iota(leg_order.begin(), leg_order.end(), 0);
    auto degrees = spin_factor ? spin_factor->remaining : spins;
    auto weights = helicities;
    // A negative slot traverses the legs backwards. Otherwise choose the first
    // leg cyclically. Rotate the spin degrees and chiral weights with the labels.
    if (first_slot < 0) {
        std::reverse(leg_order.begin(), leg_order.end());
        std::reverse(degrees.begin(), degrees.end());
        std::reverse(weights.begin(), weights.end());
    } else if (first_slot > 0) {
        std::rotate(leg_order.begin(), leg_order.begin() + first_slot, leg_order.end());
        std::rotate(degrees.begin(), degrees.begin() + first_slot, degrees.end());
        if (!weights.empty())
            std::rotate(weights.begin(), weights.begin() + first_slot, weights.end());
    }
    const bool opposite_refs = mode == vector_basis::opposite_null_references;
    const bool paired = mode == vector_basis::polarized_pairs;
    const auto max_columns = paired ? 4 * column_limit : column_limit;
    // On a massive-only chart this also orders the tensors by slash count
    // and size, so shorter directions enter the residue fit first.
    if (paired && weights.empty()) weights.resize(n);
    const auto zero = a.integer(0);
    const bool chiral = !paired && !spin_factor && !helicities.empty() &&
                        std::all_of(a.masses().begin(), a.masses().end(), [&](Id m) { return m == zero; }) &&
                        std::all_of(channels.begin(), channels.end(), [](const cut &c) {
                            return c.shell.legs.size() == 2 && c.shell.mass == "0";
                        });
    std::vector<bool> active;
    if (chiral)
        for (const auto &c : channels)
            active.push_back(!agrees(a, c, zero, controls, 71141, report));
    // A reference replacement needs both original slots of a massless vector.
    const bool partial_gauge_slot = spin_factor && std::any_of(vectors.begin(), vectors.end(), [&](int leg) {
        return a.masses()[leg - 1] == zero && spin_factor->remaining[leg - 1] != spins[leg - 1];
    });
    const auto references = partial_gauge_slot ? std::vector<reference_chart>{} : physical_references(a, channels, vectors);
    const bool gauge =
        std::any_of(vectors.begin(), vectors.end(), [&](int leg) { return a.masses()[leg - 1] == zero; });
    Id sum = zero;
    report.workers = 1;
    report.channels = channels.size();
    for (std::size_t i = 0; i < channels.size(); ++i) {
        const auto &c = channels[i];
        if (agrees(a, c, sum, controls, 11457, report))
            continue;
        auto fit = [&](int pole_limit, int degree_limit, bool overlap,
                       const reference_chart &ref = {}) -> std::optional<Id> {
            std::vector<tensor> basis;
            std::vector<const cut *> poles{&c};
            std::vector<const cut *> normalizers;
            ids inverse_ref;
            for (auto pos : ref.poles) {
                if (pos < i)
                    return {};
                normalizers.push_back(&channels[pos]);
                if (pos != i) {
                    poles.push_back(&channels[pos]);
                    inverse_ref.push_back(a.pow(channels[pos].propagator, -1));
                }
            }
            auto append = [&](auto self, std::size_t start, Id inverse) -> void {
                const int k = poles.size();
                const int refs = ref.poles.size();
                // Each bare reference numerator contributes one additional slash.
                const int budget = std::min(2 * k - 1 - refs, degree_limit);
                if (budget < 0)
                    return;
                const bool mixed = opposite_refs || paired || mode == vector_basis::mixed ||
                                   (mode == vector_basis::mixed_with_reference && (!gauge || ref.spectator));
                // Reuse the same low-degree polarized tensors on every compatible pair.
                const int generator_degree = paired ? 2 : budget;
                const auto key = std::make_tuple(ref.spectator, generator_degree, mixed, first_slot, paired);
                if (!tensors.count(key)) {
                    auto numerators = paired || spin_factor || fermions || !helicities.empty()
                                          ? spin_tensors(a, degrees, generator_degree, weights, leg_order, ref.spectator,
                                                         mixed, max_columns, opposite_refs)
                                          : polarization_numerators(a, vectors, budget);
                    if (ref.spectator) {
                        const Id clear = a.mul(ref.sandwiches);
                        for (auto &t : numerators) {
                            t.expression = a.mul({clear, t.expression});
                            t.insertions += 2 * refs;
                        }
                    }
                    if (spin_factor)
                        for (auto &t : numerators)
                            t.expression = a.mul({spin_factor->expression, t.expression});
                    tensors.emplace(key, std::move(numerators));
                }
                if (!paired && tensors.at(key).size() > column_limit - basis.size())
                    throw residue_unsupported("ordered residue basis budget exhausted on " + a.format(c.propagator));
                for (const auto &t : tensors.at(key)) {
                    if (paired && t.insertions > budget) continue;
                    if (basis.size() >= max_columns)
                        throw residue_unsupported("ordered residue basis budget exhausted on " +
                                                  a.format(c.propagator));
                    basis.push_back({a.mul({inverse, t.expression}), t.insertions - 2 * (k - 1)});
                }
                if (k >= pole_limit)
                    return;
                for (std::size_t j = start; j < channels.size(); ++j) {
                    const auto &other = channels[j];
                    if (std::find(normalizers.begin(), normalizers.end(), &other) != normalizers.end())
                        continue;
                    if (!other.supplied || !std::all_of(poles.begin(), poles.end(), [&](const cut *p) {
                            return std::find(normalizers.begin(), normalizers.end(), p) != normalizers.end() ||
                                   compatible_splits(p->shell, other.shell, n) ||
                                   (overlap && p->shell.legs != other.shell.legs);
                        }))
                        continue;
                    poles.push_back(&other);
                    self(self, j + 1, a.mul({inverse, a.pow(other.propagator, -1)}));
                    poles.pop_back();
                }
            };
            append(append, i + 1, a.mul(inverse_ref));
            report.candidates += basis.size();
            return pole_correction(a, c, sum, basis, masses, unit, spinor_pairs, points, controls, true,
                                   fermions, report);
        };
        std::optional<Id> correction;
        if (chiral) {
            try {
                auto basis = chiral_basis(a, channels, i, active, helicities, spinor_pairs);
                if (!basis.empty())
                    correction = pole_correction(a, c, sum, basis, masses, unit, spinor_pairs, points, controls,
                                                 true, fermions, report);
            } catch (const residue_unsupported &) {
                // The ordinary spinor-tensor basis can still supply this deficit.
            }
        }
        if (paired) {
            for (int degree = 0; degree <= 2 && !correction; ++degree)
                correction = fit(2, degree, false);
        } else if (!correction && opposite_refs) {
            // Each photon polarization already includes its bracket denominator.
            // Use tree-compatible propagators for the remaining poles.
            for (int k = 1; k <= n - 3 && !correction; ++k)
                for (int degree = 0; degree <= 2*k - 1 && !correction; ++degree) {
                    try {
                        correction = fit(k, degree, false);
                    } catch (const residue_unsupported&) {
                        break;
                    }
                }
        } else if (!correction && gauge) {
            // A common physical reference gives low-degree polarization tensors.
            // Its poles also obey the protection of all previously matched cuts.
            for (int degree = 0; degree <= 2 && !correction; ++degree)
                for (const auto &ref : references) {
                    try {
                        correction = fit(n - 3 + ref.poles.size(), degree, false, ref);
                    } catch (const residue_unsupported &) {
                    }
                    if (correction)
                        break;
                }
            for (int k = n - 3; k <= n - 2 && !correction; ++k)
                for (int degree = 0; degree <= 2 * k - 1 && !correction; ++degree) {
                    try {
                        correction = fit(k, degree, true);
                    } catch (const residue_unsupported &) {
                        break;
                    }
                }
        } else if (!correction && fermions) {
            for (int degree = 0; degree <= 2 * (n - 3) - 1 && !correction; ++degree)
                correction = fit(n - 3, degree, false);
        } else if (!correction)
            correction = fit(n - 3, 2 * (n - 3) - 1, false);
        if (!correction)
            throw residue_unsupported("ordered numerator basis did not reproduce the deficit on " +
                                      a.format(c.propagator));
        ++report.retained_updates;
        sum = a.add({sum, *correction});
    }
    for (const auto &c : channels)
        if (!agrees(a, c, sum, audit, 99357, report))
            throw residue_unsupported("ordered reconstruction failed its independent residue check");
    return sum;
}

// Fit each new pole with spinor words which cannot change an earlier residue.
// Each denominator paired with the selected cut is an unprotected tree split.
Id match_polarizations(Algebra& a, const std::vector<cut>& cuts, const std::vector<int>& spins,
                       const std::vector<int>& weights, const std::set<Id>& masses, Id unit,
                       parameter_grid& points, const samples& controls, const samples& audit,
                       std::map<int, std::vector<tensor>>& cache, factorization_report& report) {
    const int n = spins.size();
    const int pairs = std::accumulate(spins.begin(), spins.end(), 0) / 2;
    const bool fermions = std::find(spins.begin(), spins.end(), 1) != spins.end();
    Id sum = a.integer(0);
    for (std::size_t i = 0; i < cuts.size(); ++i) {
        const auto& c = cuts[i];
        if (agrees(a, c, sum, controls, 11457, report)) continue;
        ids partners;
        for (std::size_t j = i + 1; j < cuts.size(); ++j)
            if (cuts[j].supplied && compatible_splits(c.shell, cuts[j].shell, n))
                partners.push_back(a.pow(cuts[j].propagator, -1));
        std::optional<Id> correction;
        for (int degree = 0; degree <= 3 && !correction; ++degree) {
            if (!cache.count(degree)) {
                auto words = ordered_polarization_words(a, spins, weights, degree);
                if (fermions) std::stable_sort(words.begin(), words.end(), [&](const tensor& l, const tensor& r) {
                    return std::make_pair(l.insertions, a.cost(l.expression)) <
                           std::make_pair(r.insertions, a.cost(r.expression));
                });
                cache.emplace(degree, std::move(words));
            }
            std::vector<tensor> basis;
            for (const auto& t : cache.at(degree)) {
                if (t.insertions < 2) basis.push_back(t);
                if (t.insertions < 4)
                    for (Id other : partners)
                        basis.push_back({a.mul({t.expression, other}), t.insertions - 2});
                if (basis.size() > 6500)
                    throw residue_unsupported("ordered polarized residue basis exhausted on " + a.format(c.propagator));
            }
            if (basis.empty()) continue;
            report.candidates += basis.size();
            if (fermions && degree == 2)
                correction = fit_ordered_polarization_masses(a, c, sum, basis, masses, unit, pairs,
                                                            points, controls, report, spins);
            if (!correction)
                correction = pole_correction(a, c, sum, basis, masses, unit, pairs, points, controls, true, fermions, report);
        }
        if (!correction) throw residue_unsupported("polarized words could not match " + a.format(c.propagator));
        sum = a.add({sum, *correction});
        ++report.retained_updates;
    }
    for (const auto& c : cuts)
        if (!agrees(a, c, sum, audit, 99357, report))
            throw residue_unsupported("polarized reconstruction failed its independent residue check");
    return sum;
}
} // namespace

ordered_result ordered_residue_reconstruction(Algebra &a, const amplitude &process, const model &vertices,
                                              factorization_report &report, ordered_search search, bool require_physical_poles, bool prefer_physical_poles) {
    const int n = a.masses().size();
    if (process.particles().size() != a.masses().size())
        throw std::invalid_argument("missing external particle information");
    if (n < 5 || vertices.is_feynman())
        throw residue_unsupported(
            "ordered transverse reconstruction needs at least five external legs and constructive models");
    std::vector<int> spins, vectors, colors;
    bool has_null = false;
    for (int i = 0; i < n; ++i) {
        const auto &p = vertices.particle(process.particles()[i]);
        if (p.spin2 < 0 || p.spin2 > 2)
            throw residue_unsupported("the ordered numerator basis supports spin up to one");
        colors.push_back(p.color == 3 && process.particles()[i] == p.antiname ? -3 : p.color);
        has_null |= a.masses()[i] == a.integer(0);
        spins.push_back(p.spin2);
        if (p.spin2 == 2)
            vectors.push_back(i + 1);
    }
    for (const auto &vertex : vertices.vertices())
        if (vertex.legs.size() == process.particles().size() &&
            std::is_permutation(vertex.legs.begin(), vertex.legs.end(), process.particles().begin()))
            throw residue_unsupported("an independent elementary contact requires boundary information");
    const auto inventory = validation_detail::validation_inventory(
        a, process, amp_expression("0", process.external_masses()), false);
    const auto &channels = inventory.channels;
    ids roots = a.masses();
    std::set<Id> masses(roots.begin(), roots.end());
    for (const auto &c : channels) {
        roots.push_back(c.target);
        masses.insert(a.parse(c.shell.mass));
    }
    // A mass can enter a coupling even if its particle is never exchanged.
    // Count its dimension when lifting the sampled coefficients back to the model.
    std::set<Id> active;
    auto collect = [&](auto self, Id id) -> void {
        if (!active.insert(id).second)
            return;
        for (Id child : a.node(id).args)
            self(self, child);
    };
    for (Id root : roots)
        collect(collect, root);
    for (Id mass : masses)
        collect(collect, mass);
    for (const auto &particle : vertices.particles()) {
        Id mass = a.parse(particle.mass);
        if (active.count(mass))
            masses.insert(mass);
    }
    roots.insert(roots.end(), masses.begin(), masses.end());
    const bool symbolic =
        std::any_of(active.begin(), active.end(), [&](Id id) { return a.node(id).head == "ModelParameter"; });
    // With numerical couplings only, the kinematic samples still vary.
    auto assignments = [&](unsigned first) {
        return symbolic ? model_points(a, vertices, roots, {first}) : samples(1);
    };
    parameter_grid points(assignments);
    const auto controls = assignments(1009);
    const auto audit = assignments(1077);
    const auto probes = symbolic ? model_points(a, vertices, roots, {5381}, true) : samples{};
    if (symbolic && probes.empty()) throw residue_unsupported("missing model-parameter probes");
    if (controls.empty() || audit.empty())
        throw residue_unsupported("no independent rational model assignments");
    std::vector<numerator_shell> shells;
    for (const auto &channel : channels)
        shells.push_back(channel.shell);
    std::vector<numerator_shell> supplied_shells;
    for (const auto& c : channels) if (c.supplied) supplied_shells.push_back(c.shell);
    const bool colored = std::any_of(colors.begin(), colors.end(), [](int dim) { return dim != 1; });
    ids targets;
    for (const auto &c : channels)
        targets.push_back(c.target);
    color_decomposition color =
        colored ? decompose_color(a, colors, targets, true) : color_decomposition{{a.integer(1)}, {targets}};
    std::vector<int> helicities;
    if (has_null) {
        for (const auto &row : color.coefficients) {
            for (Id coefficient : row) {
                if (coefficient == a.integer(0))
                    continue;
                const auto weights = external_spin_weights(a, coefficient);
                if (!weights || weights->size() != spins.size())
                    continue;
                bool matches = true;
                for (int i = 0; i < n; ++i)
                    if (a.masses()[i] == a.integer(0) && std::abs((*weights)[i]) != spins[i])
                        matches = false;
                if (!matches)
                    continue;
                if (helicities.empty())
                    helicities = *weights;
                else
                    for (int i = 0; i < n; ++i)
                        if (a.masses()[i] == a.integer(0) && helicities[i] != (*weights)[i])
                            throw residue_unsupported(
                                "inconsistent external helicities in the sewn amplitudes");
            }
        }
        if (helicities.empty()) {
            // A zero channel supplies no spin weight. Labels describe the
            // helicity of a massless vector; a chiral fermion uses its model row.
            for (int i = 0; i < n; ++i) {
                const auto &name = process.particles()[i];
                int weight = 0;
                if (a.masses()[i] == a.integer(0) && spins[i]) {
                    const auto &p = vertices.particle(name);
                    if (name.size() > 2 &&
                        (name.substr(name.size() - 2) == ".+" || name.substr(name.size() - 2) == ".-"))
                        weight = name.back() == '+' ? -spins[i] : spins[i];
                    else if (spins[i] == 1 && (p.auxiliary == "L" || p.auxiliary == "R"))
                        weight = (p.auxiliary == "L") == (name == p.name) ? 1 : -1;
                    else
                        throw residue_unsupported(
                            "could not determine the massless spin weight from the lower-point model");
                }
                helicities.push_back(weight);
            }
        }
    }
    if (!transverse_quadratic_channels(a, shells, controls.front(), helicities))
        throw residue_unsupported("no nondegenerate conserved transverse shift for the physical channels");
    Id unit = a.integer(1);
    for (Id mass : a.masses())
        if (mass != a.integer(0)) {
            unit = mass;
            break;
        }
    for (int leg : vectors)
        if (a.masses()[leg - 1] != a.integer(0)) {
            unit = a.masses()[leg - 1];
            break;
        }
    const bool has_null_vector =
        std::any_of(vectors.begin(), vectors.end(), [&](int i) { return a.masses()[i - 1] == a.integer(0); });
    // Few external spin slots give a small polynomial tensor basis. Compare
    // its expression with the direct continuation instead of committing to the
    // first representation that happens to satisfy the residue constraints.
    const bool compare_tensors = !has_null_vector && std::accumulate(spins.begin(), spins.end(), 0) <= 4;
    const bool single_chirality =
        has_null &&
        std::all_of(a.masses().begin(), a.masses().end(), [&](Id m) { return m == a.integer(0); }) &&
        std::abs(std::accumulate(helicities.begin(), helicities.end(), 0)) == 2 * (n - 4) &&
        std::all_of(channels.begin(), channels.end(),
                    [](const cut &c) { return c.shell.legs.size() == 2 && c.shell.mass == "0"; });
    // Use the same shift and physical-pole inventory in every color coefficient.
    // A color component with a zero target on a cut must still satisfy that cut.
    ids retained_components, reduced_components;
    tensor_cache tensors;
    report.channels = channels.size();
    report.workers = 1;
    // If a color coefficient needs a different cut order, compare those
    // orders for the remaining coefficients of the same amplitude as well.
    bool used_reference_order = false;
    bool shared_brackets_recovered_component = false;
    std::set<Id> external_fermion_masses;
    for (int i = 0; i < n; ++i)
        if (spins[i] == 1 && a.masses()[i] != a.integer(0))
            external_fermion_masses.insert(a.masses()[i]);
    auto inverse_fermion_mass = [&](Id expression) {
        return std::any_of(external_fermion_masses.begin(), external_fermion_masses.end(),
                           [&](Id mass) { return has_inverse_mass(a, expression, mass); });
    };
    for (std::size_t component = 0; component < color.tensors.size(); ++component) {
        auto original = channels;
        for (std::size_t i = 0; i < original.size(); ++i)
            original[i].target = color.coefficients[component][i];
        auto sorted = original;
        std::stable_sort(sorted.begin(), sorted.end(),
                         [&](const cut &l, const cut &r) { return a.cost(l.target) < a.cost(r.target); });
        std::vector<std::vector<cut>> orders{sorted, original};
        std::reverse(sorted.begin(), sorted.end());
        orders.push_back(std::move(sorted));
        factorization_report selected;
        std::set<std::pair<vector_basis, ids>> tried;
        std::optional<ordered_result> best;
        amplitude_form_size best_score{};
        std::string reason;
        const bool mixed_vectors = has_null_vector && std::any_of(vectors.begin(), vectors.end(), [&](int leg) {
            return a.masses()[leg - 1] != a.integer(0);
        });
        // A cut at fixed mass can trade a chirality flip for a momentum
        // insertion divided by the fermion mass. Filter forbidden poles first,
        // then rank by explicit inverse masses and finally by the model's size
        // and pole preference. A single ranking avoids order-dependent choices.
        bool best_has_inverse = false;
        auto prefer = [](const amplitude_form_size& size, bool inverse,
                         const amplitude_form_size& other, bool other_inverse) {
            if (inverse != other_inverse) return !inverse;
            return size.preferred_to(other);
        };
        auto consider = [&](Id raw, const factorization_report &attempt, bool regular_only = false) {
            amp_expression reduced(a, raw, process.external_masses());
            reduced.reduce();
            const Id reduced_root = validation_detail::import_expression(a, reduced);
            Id compact = contract_model_couplings(a, reduced_root, vertices);
            compact = collect_scalar_factors(a, compact, 3);
            compact = collect_simple_fractions(a, compact);
            compact = collect_parameter_monomials(a, compact);
            auto score = [&](Id id) {
                const bool physical = (require_physical_poles || prefer_physical_poles) &&
                    validation_detail::nonphysical_factors(a, id, supplied_shells).empty();
                return amplitude_form_size{reported_expression_complexity(a, id), a.cost(id), physical};
            };
            std::optional<amplitude_form_size> selected_size;
            bool selected_has_inverse = false;
            const Id forms[] = {compact, reduced_root, raw};
            const int count = (require_physical_poles || prefer_physical_poles) ? 3 : 2;
            for (int index = 0; index < count; ++index) {
                const Id form = forms[index];
                if (std::find(forms, forms + index, form) != forms + index) continue;
                const bool inverse = inverse_fermion_mass(form);
                if (regular_only && inverse) continue;
                const auto size = score(form);
                if (require_physical_poles && !size.physical) continue;
                if (!selected_size || prefer(size, inverse, *selected_size, selected_has_inverse)) {
                    compact = form;
                    selected_size = size;
                    selected_has_inverse = inverse;
                }
            }
            if (!selected_size) {
                reason = "no eligible numerator representation on the supplied channels";
                return false;
            }
            const auto size = *selected_size;
            if (!best || prefer(size, selected_has_inverse, best_score, best_has_inverse)) {
                // The fit may interpolate correlated mass ratios. Test the
                // simplified result while changing one model input at a time.
                for (const auto &c : original)
                    if (!agrees(a, c, compact, probes, 28277, report)) {
                        reason = "independent parameter probe failed on " + a.format(c.propagator);
                        return false;
                    }
                best = ordered_result{raw, compact};
                best_score = size;
                best_has_inverse = selected_has_inverse;
                selected = attempt;
            }
            return true;
        };
        std::size_t fallback_orders = 0;
        auto fit_shared_brackets = [&] {
            ++fallback_orders;
            factorization_report attempt;
            try {
                if (auto result = fit_ordered_retained(a, original, helicities, spins,
                        retained_basis::shared_brackets, points, controls, audit, attempt))
                    return consider(*result, attempt);
            } catch (const residue_unsupported &e) {
                reason = e.what();
            }
            return false;
        };
        auto save_component = [&](std::size_t orders_tried) {
            report.retained_updates += selected.retained_updates;
            report.channel_orders += orders_tried;
            report.training_samples += selected.training_samples;
            report.validation_samples += selected.validation_samples;
            report.candidates += selected.candidates;
            retained_components.push_back(a.mul({color.tensors[component], best->retained_sum}));
            reduced_components.push_back(a.mul({color.tensors[component], best->reduced}));
        };
        auto try_cubic = [&](bool cyclic) {
            if (colored || !has_null_vector) return false;
            std::vector<int> spectators;
            for (const auto& chart : physical_references(a, original, vectors))
                spectators.push_back(chart.spectator);
            factorization_report attempt;
            try {
                const auto forms = ordered_cubic_candidates(a, process, vertices, orders.front(),
                    vectors, helicities, spectators, cyclic && !require_physical_poles, controls, audit, attempt);
                for (Id form : forms)
                    if (consider(form, attempt)) return true;
            } catch (const residue_unsupported& error) {
                reason = error.what();
            }
            return false;
        };
        if (search == ordered_search::cyclic_presentation && try_cubic(true)) {
            save_component(1);
            continue;
        }
        if (search == ordered_search::polarizations) {
            const auto fermions = std::count(spins.begin(), spins.end(), 1);
            const auto charts = physical_references(a, original, vectors);
            reason = "no admissible physical spectator and polarization basis";
            if (has_null_vector && n == 5 && (fermions == 0 || fermions == 2) && !charts.empty()) {
                if (fermions == 2) {
                    // Exchange cuts often have fewer independent model monomials.
                    // Try those and their complementary radiation-first order.
                    const auto first = orders.front();
                    for (bool radiation_first : {true, false}) {
                        auto sorted = first;
                        std::stable_partition(sorted.begin(), sorted.end(), [&](const cut& c) {
                            bool radiation = std::any_of(c.shell.legs.begin(), c.shell.legs.end(), [&](int leg) {
                                return spins[leg-1] == 2 && a.masses()[leg-1] == a.integer(0);
                            });
                            return radiation == radiation_first;
                        });
                        orders.insert(orders.begin(), std::move(sorted));
                    }
                }
                std::map<int, std::vector<tensor>> words;
                std::set<ids> seen_orders;
                for (const auto& order : orders) {
                    ids keys;
                    for (const auto& c : order) keys.push_back(c.propagator);
                    if (!seen_orders.insert(keys).second) continue;
                    ++fallback_orders;
                    factorization_report attempt;
                    try {
                        Id raw = match_polarizations(a, order, spins, helicities, masses, unit,
                                                     points, controls, audit, words, attempt);
                        reason = "the physical spectator substitution failed its independent residue check";
                        for (const auto& chart : charts) {
                            std::map<Id, reference_choice> choices;
                            for (int k : vectors) {
                                if (a.masses()[k-1] != a.integer(0)) continue;
                                Id side = a.atom(helicities[k-1] > 0 ? "\"Square\"" : "\"Angle\"");
                                Id xi = a.call("Spinor", {a.atom("\"Xi\""), side, a.integer(k)});
                                choices.emplace(xi, reference_choice{k, chart.spectator, true});
                            }
                            Id physical = replace_external_references(a, raw, choices);
                            if (std::all_of(original.begin(), original.end(), [&](const cut& c) {
                                return agrees(a, c, physical, audit, 91283, attempt);
                            }) && consider(physical, attempt)) {
                                if (std::all_of(original.begin(), original.end(), [&](const cut& c) {
                                    return agrees(a, c, best->reduced, audit, 47653, attempt);
                                })) break;
                                best.reset();
                            }
                        }
                    } catch (const residue_unsupported& e) { reason = e.what(); }
                    if (best) break;
                }
            }
            if (!best) throw ordered_basis_exhausted("polarization reconstruction: " + reason);
            save_component(fallback_orders);
            continue;
        }
        // Once a color coefficient required this basis, the old construction
        // was unresolved. Try the same inexpensive fit on the remaining colors.
        if (shared_brackets_recovered_component && fit_shared_brackets()) {
            save_component(1);
            continue;
        }
        tensor_cache factored_tensors;
        auto fit_tensors = [&](const std::vector<cut> &order, vector_basis mode, int first_slot = 0,
                               const ordered_spin_factor *factor = nullptr) {
            factorization_report attempt;
            try {
                const auto candidate = match_order(a, order, n, spins, vectors, helicities, masses, unit,
                                                   points, controls, audit, factor ? factored_tensors : tensors,
                                                   attempt, mode, first_slot, factor);
                return consider(candidate, attempt, first_slot < 0);
            } catch (const residue_unsupported &e) {
                reason = e.what();
            }
            return false;
        };
        // Try one angle and one square spinor for each massive vector first.
        const auto attempts = (mixed_vectors ? 2 : 1) * orders.size();
        for (std::size_t index = 0; index < attempts; ++index) {
            const bool polarized_vectors = index < orders.size();
            if (index == orders.size() && best && !used_reference_order) break;
            const auto &order = orders[index % orders.size()];
            ids keys;
            for (const auto &c : order)
                keys.push_back(c.propagator);
            const auto mode = polarized_vectors ? vector_basis::mixed_with_reference : vector_basis::unrestricted;
            if (!tried.emplace(mode, keys).second)
                continue;
            if (single_chirality && fit_tensors(order, mode))
                continue;
            bool found = false;
            if (polarized_vectors && (has_null || colored)) {
                for (auto basis : {retained_basis::sewn, retained_basis::expanded}) {
                    factorization_report attempt;
                    try {
                        if (auto candidate = fit_ordered_retained(a, order, helicities, spins, basis, points,
                                                                  controls, audit, attempt)) {
                            found = consider(*candidate, attempt);
                            if (found) break;
                        }
                    } catch (const residue_unsupported &e) {
                        reason = e.what();
                    }
                }
            }
            if (!single_chirality && (!found || compare_tensors))
                fit_tensors(order, mode);
        }
        if (search == ordered_search::primary) {
            if (!best) throw ordered_basis_exhausted(reason);
            save_component(tried.size());
            continue;
        }
        // Two nontrivial lower-point amplitudes can supply an entire continuation
        // on their common cut. Fit their coefficients against all cuts, including
        // the cuts whose own continuation has inadmissible poles or shift degree.
        if (!best && std::any_of(original.begin(), original.end(), [n](const cut &c) {
                const auto size = static_cast<int>(c.shell.legs.size());
                return c.supplied && size >= 3 && n - size >= 3;
            })) {
            factorization_report attempt;
            try {
                if (auto result = fit_ordered_retained(a, original, helicities, spins,
                        retained_basis::whole_products, points, controls, audit, attempt))
                    consider(*result, attempt);
            } catch (const residue_unsupported &e) {
                reason = e.what();
            }
        }
        if (!best && search == ordered_search::usual && n >= 6 && try_cubic(false)) {
            save_component(tried.size() + 1);
            continue;
        }
        const bool single_mass_scale = unit != a.integer(1) &&
            std::all_of(masses.begin(), masses.end(), [&](Id m) { return m == unit || m == a.integer(0); });
        // An unrestricted solution can introduce inverse powers of the only mass scale.
        // Lower-pole, low-degree directions may then close with fewer cancellations.
        if (!best || (single_mass_scale && has_inverse_mass(a, best->reduced, unit))) {
            // A large unrestricted basis may exhaust its budget before the lower-pole
            // pieces are tested. Keep those directions in a separate, bounded fit.
            for (auto basis : {retained_basis::linear_remainders, retained_basis::mass_regular,
                               retained_basis::quadratic_remainders, retained_basis::compact_expanded}) {
                // After the linear span fails, try two insertions with no inverse fermion
                // masses first. Keep the unrestricted remainder span as a fallback.
                if (basis != retained_basis::linear_remainders && best) break;
                std::set<ids> alternative_orders;
                for (const auto &order : orders) {
                    ids keys;
                    for (const auto &c : order) keys.push_back(c.propagator);
                    if (!alternative_orders.insert(keys).second) continue;
                    factorization_report attempt;
                    try {
                        if (auto result = fit_ordered_retained(a, order, helicities, spins,
                                basis, points, controls, audit, attempt))
                            consider(*result, attempt);
                    } catch (const residue_unsupported &e) {
                        reason = e.what();
                    }
                }
            }
        }
        // Restricting each massive vector to an angle-square pair can leave
        // a residue outside the bounded numerator basis. With fermion spinors
        // present, also allow two angle or two square endpoints on that vector.
        const bool has_fermion = std::find(spins.begin(), spins.end(), 1) != spins.end();
        if (!best && !has_null_vector && !vectors.empty() && has_fermion) {
            for (const auto &order : orders) {
                ids keys;
                for (const auto &c : order) keys.push_back(c.propagator);
                if (tried.emplace(vector_basis::unrestricted, keys).second)
                    fit_tensors(order, vector_basis::unrestricted);
            }
        }
        // Matching a reference pole early prevents its use in subsequent
        // corrections. Place each reference's physical poles last, preserving
        // the relative order of the other cuts.
        if ((!best || used_reference_order) && has_null_vector) {
            // With a massive vector, its angle-square basis can remain small
            // even for terms carrying no explicit reference momentum.
            const auto mode = mixed_vectors ? vector_basis::mixed : vector_basis::mixed_with_reference;
            for (const auto &ref : physical_references(a, original, vectors)) {
                std::set<Id> reference_poles;
                for (auto i : ref.poles)
                    reference_poles.insert(original[i].propagator);
                auto order = orders.front();
                std::stable_partition(order.begin(), order.end(), [&](const cut &c) {
                    return !reference_poles.count(c.propagator);
                });
                ids keys;
                for (const auto &c : order) keys.push_back(c.propagator);
                if (tried.emplace(mode, keys).second && fit_tensors(order, mode))
                    used_reference_order = true;
            }
        }
        // The last slash momentum is eliminated by conservation. Changing that
        // choice changes the independent tensors selected on each cut. This can
        // remove inverse fermion masses that cancel only in the complete sum.
        std::set<ids> reversed_orders;
        if (!external_fermion_masses.empty() && (!best || best_has_inverse)) {
            for (const auto &order : orders) {
                ids keys;
                for (const auto &c : order) keys.push_back(c.propagator);
                if (reversed_orders.insert(keys).second)
                    fit_tensors(order, vector_basis::unrestricted, -1);
            }
        }
        // The unrestricted tensor basis can exhaust its budget even after
        // reversing the momentum order. For a fermion line with massive
        // vectors, retry the five-point two-pole fit with each polarization
        // kept as an angle-square pair. No reference substitution is needed.
        if (best && best_has_inverse && n == 5 && !has_null_vector && !vectors.empty() &&
            std::count(spins.begin(), spins.end(), 1) == 2) {
            const auto weights = helicities.empty() ? std::vector<int>(n, 0) : helicities;
            std::map<int, std::vector<tensor>> words;
            std::set<ids> seen;
            for (const auto& order : orders) {
                ids keys;
                for (const auto& c : order) keys.push_back(c.propagator);
                if (!seen.insert(keys).second) continue;
                ++fallback_orders;
                factorization_report attempt;
                try {
                    const auto raw = match_polarizations(a, order, spins, weights, masses, unit,
                                                         points, controls, audit, words, attempt);
                    consider(raw, attempt, true);
                    if (!best_has_inverse) break;
                } catch (const residue_unsupported&) {
                    // Keep the independently checked fit if no regular basis closes.
                }
            }
        }
        // A correction cannot change a pole already matched. Group cuts that
        // share an external leg so their common poles remain available together.
        if (!best) {
            for (int leg = n; leg >= 1 && !best; --leg) {
                for (bool first : {true, false}) {
                    auto order = orders.front();
                    std::stable_partition(order.begin(), order.end(), [&](const cut &c) {
                        const auto &legs = c.shell.legs;
                        const bool contains = std::find(legs.begin(), legs.end(), leg) != legs.end();
                        return contains == first;
                    });
                    ids keys;
                    for (const auto &c : order) keys.push_back(c.propagator);
                    if (tried.emplace(vector_basis::mixed, keys).second &&
                        fit_tensors(order, vector_basis::mixed))
                        break;
                }
            }
        }
        // The bounded basis also depends on which slash is eliminated by
        // momentum conservation. Try the other choices on unresolved cuts.
        std::size_t cyclic_orders = 0;
        if (!best && !external_fermion_masses.empty()) {
            for (int first_slot = 1; first_slot < n && !best; ++first_slot) {
                for (auto mode : {vector_basis::mixed_with_reference, vector_basis::unrestricted}) {
                    std::set<ids> seen;
                    for (const auto &order : orders) {
                        ids keys;
                        for (const auto &c : order) keys.push_back(c.propagator);
                        if (!seen.insert(keys).second) continue;
                        ++cyclic_orders;
                        if (fit_tensors(order, mode, first_slot)) break;
                    }
                    if (best) break;
                }
            }
        }
        if (!best && !fallback_orders && fit_shared_brackets()) {
            shared_brackets_recovered_component = true;
        }
        // Powers of spinor sums hide terms that carry different regular remainders.
        // Expose those terms only after the existing residue bases have failed.
        if (!best) {
            std::set<ids> polynomial_orders;
            for (const auto &order : orders) {
                ids keys;
                for (const auto &c : order) keys.push_back(c.propagator);
                if (!polynomial_orders.insert(keys).second) continue;
                ++fallback_orders;
                factorization_report attempt;
                try {
                    if (auto result = fit_ordered_retained(a, order, helicities, spins,
                            retained_basis::polynomial_remainders, points, controls, audit, attempt))
                        if (consider(*result, attempt)) break;
                } catch (const residue_unsupported &e) {
                    reason = e.what();
                }
            }
        }
        // A residue can have a fixed spin factor while its scalar coefficient
        // varies between cuts. Fit the remaining spin slots one cut at a time.
        if (!best) {
            if (auto factor = shared_shift_factor(a, original, spins, helicities)) {
                for (auto mode : {vector_basis::mixed_with_reference, vector_basis::mixed, vector_basis::unrestricted}) {
                    std::set<ids> seen;
                    for (const auto &order : orders) {
                        ids keys;
                        for (const auto &c : order) keys.push_back(c.propagator);
                        if (!seen.insert(keys).second) continue;
                        ++fallback_orders;
                        if (fit_tensors(order, mode, 0, &*factor)) break;
                    }
                    if (best) break;
                }
            }
        }
        // Some channels need many tensor directions, each with few slashes.
        // Work on at most two compatible physical poles at once. A single
        // pole still allows only one slash, preserving decay under the shift.
        if (!best) {
            std::set<ids> seen;
            for (const auto &order : orders) {
                ids keys;
                for (const auto &c : order) keys.push_back(c.propagator);
                if (!seen.insert(keys).second) continue;
                ++fallback_orders;
                if (fit_tensors(order, vector_basis::polarized_pairs)) break;
            }
        }
        if (!best && prefer_physical_poles && !require_physical_poles && has_null_vector) {
            std::set<int> null_weights;
            for (int leg : vectors)
                if (a.masses()[leg-1] == a.integer(0)) null_weights.insert(helicities[leg-1]);
            if (null_weights.size() == 2) {
                // Keep these tensors separate from the massive-reference basis.
                tensor_cache paired_spinors;
                validation_parameter_points assignments;
                for (const auto& pt : audit) {
                    assignments.emplace_back();
                    for (const auto& [parameter, value] : pt)
                        assignments.back().emplace_back(a.format(parameter), a.format(a.exact(value)));
                }
                for (const auto& order : orders) {
                    ++fallback_orders;
                    factorization_report attempt;
                    try {
                        Id raw = match_order(a, order, n, spins, vectors, helicities, masses, unit,
                            points, controls, audit, paired_spinors, attempt, vector_basis::opposite_null_references, 0);
                        amp_expression image(a, raw, process.external_masses());
                        const auto inv = validation_detail::validation_inventory(a, process, image, false);
                        if (validation_detail::locality_status(a, inv, assignments, 61141) == check_outcome::pass &&
                            consider(raw, attempt)) break;
                    } catch (const residue_unsupported& e) {
                        reason = e.what();
                    }
                }
            }
        }
        if (!best)
            throw ordered_basis_exhausted("ordered physical-pole reconstruction: " + reason);
        save_component(tried.size() + reversed_orders.size() + cyclic_orders + fallback_orders);
    }
    return {a.add(retained_components), a.add(reduced_components)};
}

} // namespace hepcat
