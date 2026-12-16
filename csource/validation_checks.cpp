#include "validation_inventory.hpp"
#include "validation_checks.hpp"
#include "validation_color.hpp"
#include "chart_scalar.hpp"
#include "high_energy_chart.hpp"
#include "native_fit.hpp"

#include <algorithm>
#include <exception>
#include <limits>
#include <set>

namespace hepcat {
namespace {
using point = std::map<Id, mpq_class>;
using validation_detail::cut_inventory;
constexpr auto pass = check_outcome::pass, fail = check_outcome::fail, unresolved = check_outcome::unresolved;

std::vector<point> assignments(Algebra& a, const validation_parameter_points& values) {
    std::vector<point> result;
    for (auto& group : values) {
        point p;
        for (const auto& [name, value] : group) {
            Id id = a.parse(name);
            mpq_class q;
            if (!chart_detail::free_parameter(a.node(id)) || !a.number(a.parse(value), q))
                throw std::invalid_argument(
                    "exact chart parameters require scalar names and rational values");
            if (!p.emplace(id, q).second)
                throw std::invalid_argument("duplicate chart parameter");
        }
        if (std::find(result.begin(), result.end(), p) == result.end())
            result.push_back(std::move(p));
    }
    if (result.empty())
        result.emplace_back();
    return result;
}

// Keep confirmation charts outside the small consecutive chart ordinals used by
// the fitting routines. For cut charts the last two bits select chiral branches.
std::size_t chart_index(std::size_t seed, std::size_t ordinal, std::size_t retry) {
    constexpr auto domain = std::size_t(1) << (std::numeric_limits<std::size_t>::digits - 1);
    return domain |
           ((chart_detail::mix(seed ^ chart_detail::mix(ordinal)) & (domain - 1)) & ~std::size_t(255)) |
           (retry * 4) | (ordinal % 4);
}

template <class F> auto at_chart(std::size_t seed, std::size_t j, F evaluate) {
    for (std::size_t retry = 0;; ++retry) {
        try {
            return evaluate(chart_index(seed, j, retry));
        } catch (const residue_singular&) {
            if (retry == 63)
                throw;
        }
    }
}

// All color projections use the same chart index. Evaluate them together
// to share spinors, kinematic subexpressions and exact Laurent limits.
auto projected_residues(const Algebra& a, const numerator_shell& shell, const std::vector<Id>& pairs,
                        const point& params, std::size_t seed, std::size_t ordinal) {
    auto values = at_chart(seed, ordinal, [&](auto chart) {
        try {
            return residue_components(a, shell, pairs, chart, params);
        } catch (const residue_singular&) {
            if (pairs.size() == 2) throw;
            // A singular frame affects every projection, so retry the group.
            // Otherwise only some expressions need a different chart.
            (void)residue_components(a, shell, {}, chart, params);
            return std::vector<std::array<mpq_class, 4>>{};
        }
    });
    if (!values.empty()) return values;
    // Outside the shared retry loop, replay this ordinal independently.
    // Each pair keeps its own original branch and 64-attempt budget.
    for (std::size_t k = 0; k < pairs.size(); k += 2) {
        auto pair = at_chart(seed, ordinal, [&](auto chart) {
            return residue_components(a, shell, {pairs[k], pairs[k + 1]}, chart, params);
        });
        values.insert(values.end(), pair.begin(), pair.end());
    }
    return values;
}

builtin_check physical(const Algebra& a, const std::vector<Id>& pairs,
                       const validation_detail::channel_obligation& channel,
                       const std::vector<point>& points, std::size_t count, std::size_t seed) {
    builtin_check row{channel.in_model ? "Physical" : "Spurious", a.format(channel.propagator), pass, 0, {}};
    try {
        for (const auto& params : points) {
            for (std::size_t j = 0; j < count; ++j) {
                auto values = projected_residues(a, channel.shell, pairs, params, seed, row.samples);
                ++row.samples;
                for (std::size_t i = 0; i < values.size(); i += 2) {
                    if (values[i] == values[i + 1]) continue;
                    row.status = fail;
                    auto mismatch = std::mismatch(values[i].begin(), values[i].end(), values[i + 1].begin());
                    const char* basis[] = {"1", "sqrt(2)", "i", "i sqrt(2)"};
                    auto k = mismatch.first - values[i].begin();
                    row.detail = std::string("Signed residue difference in the coefficient of ") + basis[k] +
                                 " = " + mpq_class(*mismatch.first - *mismatch.second).get_str();
                    return row;
                }
            }
        }
        row.detail = channel.supplied ? "Agrees with the signed sewn product"
                                      : "Vanishing residue on an unlisted channel";
    } catch (const std::exception& error) {
        row.status = unresolved;
        row.detail = error.what();
    }
    return row;
}

bool explicit_reference(const Algebra& a, Id root) {
    std::set<Id> visited;
    std::vector<Id> todo{root};
    while (!todo.empty()) {
        Id id = todo.back();
        todo.pop_back();
        if (!visited.insert(id).second)
            continue;
        const auto& n = a.node(id);
        if (n.head == "Spinor" && !n.args.empty() && a.node(n.args.front()).head == "\"Xi\"")
            return true;
        todo.insert(todo.end(), n.args.begin(), n.args.end());
    }
    return false;
}

builtin_check spurious(Algebra& a, const cut_inventory& inventory, const std::vector<point>& params,
                       std::size_t sample_offset, const std::vector<Id>& unavailable = {}) {
    builtin_check row{"Spurious", "Kinematic denominator cancellation", pass, 0, {}};
    if (inventory.other_denominators.empty()) {
        row.detail = unavailable.empty() ? "Every kinematic denominator is covered by a propagator check"
                                         : "No additional kinematic denominators outside the propagator inventory";
        return row;
    }
    // The location of an allowed pole is known even if its residue needs
    // an as-yet unavailable lower amplitude. Clear each such factor once.
    std::vector<Id> factors{inventory.final};
    factors.insert(factors.end(), unavailable.begin(), unavailable.end());
    for (const auto& channel : inventory.channels)
        if (channel.supplied)
            factors.push_back(channel.propagator);
    Id cleared = a.mul(std::move(factors));
    std::vector<bool> varied(inventory.other_denominators.size());
    std::size_t pairings = a.masses().size() + a.masses().size() % 2 - 1;
    try {
        for (const auto& binding : params) {
            std::fill(varied.begin(), varied.end(), false);
            for (std::size_t j = 0; j < pairings; ++j) {
                auto check = at_chart(sample_offset, row.samples, [&](auto chart) {
                    return regularity_chart(a, cleared, inventory.other_denominators, chart, j, binding);
                });
                ++row.samples;
                if (!check.polynomial) {
                    row.status = fail;
                    row.detail =
                        "A finite pole remains after multiplication by the physical propagator denominators";
                    return row;
                }
                for (std::size_t k = 0; k < varied.size(); ++k)
                    varied[k] = varied[k] || check.varied[k];
            }
            auto missed = std::find(varied.begin(), varied.end(), false);
            if (missed != varied.end()) {
                row.status = unresolved;
                row.detail = "Denominator constant on all probed deformations: " +
                             a.format(inventory.other_denominators[std::size_t(missed - varied.begin())]);
                return row;
            }
        }
        row.detail = "Every detected denominator varied; the cleared expression was polynomial on every "
                     "sampled prime-field chart";
    } catch (const std::exception& error) {
        row.status = unresolved;
        row.detail = error.what();
    }
    return row;
}

builtin_check energy_check(const Algebra& a, Id final, int bound, const std::vector<point>& points,
                           std::size_t energy_directions, std::size_t offset, std::size_t workers) {
    builtin_check energy{"HighEnergy", "Fixed-angle E^" + std::to_string(bound), pass, 0, {}};
    bool all_spins = true;
    try {
        // Every direction owns its Laurent series and coherent spin grid.
        // Keep the original chart ordinals, including on singular retries.
        // Consume completed charts in order so the first failure, exception
        // and sample count are identical to a serial validation.
        if (!energy_directions || points.size() > std::numeric_limits<std::size_t>::max() / energy_directions)
            throw std::invalid_argument("Invalid high-energy sample count");
        const auto count = points.size() * energy_directions;
        const auto width = std::max<std::size_t>(1, workers);
        while (energy.samples < count && energy.status == pass) {
            const auto start = energy.samples;
            const auto n = std::min(count - start, width);
            std::vector<energy_chart_validation> results(n);
            std::vector<std::exception_ptr> errors(n);
            fit_detail::parallel_indices(n, n, [&](std::size_t i) {
                const auto ordinal = start + i;
                const auto& params = points[ordinal / energy_directions];
                try {
                    results[i] = at_chart(offset, ordinal, [&](auto chart) {
                        return high_energy_validate_chart(a, final, bound, chart, params);
                    });
                } catch (...) {
                    errors[i] = std::current_exception();
                }
            });
            for (std::size_t i = 0; i < n; ++i) {
                if (errors[i]) std::rethrow_exception(errors[i]);
                ++energy.samples;
                all_spins &= results[i].exhaustive_spin;
                if (!results[i].passes) {
                    energy.status = fail;
                    energy.detail = "A nonzero Laurent coefficient exceeds the requested power";
                    break;
                }
            }
        }
        if (energy.status == pass)
            energy.detail = all_spins ? "Bound holds on each chart for every coherent spin coefficient"
                                      : "Bound holds on the sampled coherent spin projections";
    } catch (const std::exception& error) {
        energy.status = unresolved;
        energy.detail = error.what();
    }
    return energy;
}

// Count the actual chart evaluations across distinct spanning components.
template <class T, class F> builtin_check components(const std::set<T>& versions, F evaluate) {
    builtin_check out;
    bool first = true;
    for (const auto& id : versions) {
        auto row = evaluate(id);
        if (first) {
            out = row;
            first = false;
        } else {
            out.samples += row.samples;
            if (row.status == fail || (out.status == pass && row.status == unresolved)) {
                out.status = row.status;
                out.detail = row.detail;
            }
        }
        if (out.status == fail)
            break;
    }
    if (versions.size() > 1)
        out.detail += " (" + std::to_string(versions.size()) + " independent color projections)";
    return out;
}
} // namespace

std::optional<mpq_class> validation_detail::residue_normalization(
    Algebra& a, const amplitude& process, const amp_expression& proposal,
    const validation_parameter_points& parameters, const std::vector<int>& colors) {
    auto inventory = validation_inventory(a, process, proposal);
    const auto points = assignments(a, parameters);
    fundamental_color_projections projection(a, colors);
    for (const auto& channel : inventory.channels) {
        if (!channel.supplied || channel.target == a.integer(0)) continue;
        const auto components = projection.independent_components({inventory.final, channel.target});
        for (const auto& pair : components) {
            if (pair[1] == a.integer(0)) continue;
            for (unsigned branch = 0; branch < 4; ++branch) {
                try {
                    const auto values = at_chart(49193, branch, [&](auto chart) {
                        return residue_components(a, channel.shell, pair, chart, points.front());
                    });
                    std::optional<mpq_class> scale;
                    for (unsigned i = 0; i < 4; ++i) {
                        if (values[0][i] == 0) {
                            if (values[1][i] != 0) return {};
                        } else {
                            mpq_class ratio = values[1][i] / values[0][i];
                            if (scale && ratio != *scale) return {};
                            scale = std::move(ratio);
                        }
                    }
                    if (scale && *scale != 0) return scale;
                } catch (const residue_singular&) {
                    // A sibling branch or another physical channel may be regular.
                }
            }
        }
    }
    // A contact term or an identically zero process has no normalization witness.
    // Leave its proposed value untouched for the ordinary physical checks.
    return mpq_class(1);
}

check_outcome validation_detail::locality_status(Algebra& a, const cut_inventory& inventory,
                                                  const validation_parameter_points& parameters,
                                                  std::size_t offset) {
    return spurious(a, inventory, assignments(a, parameters), offset).status;
}

std::vector<builtin_check> native_builtin_checks(const amplitude& process, const amp_expression& expression,
                                                 int bound,
                                                 const validation_parameter_points& parameter_points,
                                                 std::size_t samples_per_cut, std::size_t energy_directions,
                                                 std::size_t offset,
                                                 const std::vector<int>& color_representations,
                                                 std::size_t workers) {
    return validation_detail::sewing_builtin_checks(process, expression, bound, parameter_points,
        samples_per_cut, energy_directions, offset, color_representations, workers, {});
}

std::vector<builtin_check> validation_detail::sewing_builtin_checks(
        const amplitude& process, const amp_expression& expression, int bound,
        const validation_parameter_points& parameter_points, std::size_t samples_per_cut,
        std::size_t energy_directions, std::size_t offset, const std::vector<int>& color_representations,
        std::size_t workers, const std::vector<numerator_shell>& unavailable, bool residues_only) {
    if (samples_per_cut < 4 || energy_directions == 0)
        throw std::invalid_argument(
            "validation requires all four cut branches and at least one energy direction");
    if (process.external_masses().size() != expression.particle_count())
        throw std::invalid_argument("validation expression has incompatible external multiplicity");
    Algebra a;
    std::vector<Id> masses;
    for (const auto& mass : process.external_masses())
        masses.push_back(a.parse(mass));
    a.setKinematics(std::move(masses), {});
    auto points = assignments(a, parameter_points);
    auto final = validation_detail::import_expression(a, expression);
    std::vector<builtin_check> rows;
    if (!explicit_reference(a, final))
        rows.push_back({"Reference", "Reference independence", pass, 0, "No explicit Xi spinors"});
    try {
        auto inventory = validation_detail::validation_inventory(a, process, expression);
        std::vector<Id> clear;
        if (!unavailable.empty()) {
            // A cut can also be found by scanning a neighboring residue or
            // the proposal. Never compare its missing signed sum against zero.
            std::set<std::pair<std::vector<int>, Id>> excluded;
            for (const auto& shell : unavailable) {
                const auto mass = a.parse(shell.mass);
                if (!excluded.emplace(shell.legs, mass).second) continue;
                std::vector<Id> legs;
                for (int i : shell.legs) legs.push_back(a.integer(i));
                const auto momentum = a.call("Mom", {a.call("Multiparticle", std::move(legs))});
                clear.push_back(a.call("PropDen", {momentum, mass}));
            }
            auto& channels = inventory.channels;
            channels.erase(std::remove_if(channels.begin(), channels.end(), [&](const auto& channel) {
                return excluded.count({channel.shell.legs, a.parse(channel.shell.mass)});
            }), channels.end());
        }
        std::vector<Id> roots{inventory.final};
        for (const auto& channel : inventory.channels)
            roots.push_back(channel.target);
        validation_detail::fundamental_color_projections projection(a, color_representations);
        // Residues, absence of a spurious pole and fixed-angle upper bounds
        // are linear conditions on the color tensor. Exact spanning rows
        // cover every assignment, including coherent interference directions.
        auto versions = projection.independent_components(roots);
        if (!process.factorization_products_generated() && process.factorization_products().empty()) {
            rows.push_back({"Physical", "Factorization inventory", unresolved, 0,
                            "No channel products were generated or supplied"});
        } else if (inventory.channels.empty()) {
            if (unavailable.empty())
                rows.push_back({"Physical", "Factorization inventory", pass, 0,
                                "Generated process has no exchange channels"});
        } else {
            // Residues are linear in the two roots. Use a pair of IDs for
            // de-duplication because their difference can contain distinct sewn
            // helicity weights across summands.
            // Every channel reads the same immutable expressions and owns its
            // chart arithmetic. Retain model order in the finished report.
            const auto count = inventory.channels.size();
            const auto threads = workers ? workers : std::max(1u, std::thread::hardware_concurrency());
            const auto first = rows.size();
            rows.resize(first + count);
            fit_detail::parallel_indices(count, std::min(count, threads), [&](std::size_t i) {
                std::set<std::pair<Id, Id>> distinct;
                for (const auto& v : versions)
                    distinct.emplace(v.front(), v[i + 1]);
                const auto& channel = inventory.channels[i];
                if (distinct.size() > 1) {
                    std::vector<Id> pairs;
                    pairs.reserve(2 * distinct.size());
                    for (const auto& [root, target] : distinct) {
                        pairs.push_back(root);
                        pairs.push_back(target);
                    }
                    auto batch = physical(a, pairs, channel, points, samples_per_cut, offset);
                    if (batch.status == pass) {
                        batch.samples *= distinct.size();
                        batch.detail += " (" + std::to_string(distinct.size()) + " independent color projections)";
                        rows[first + i] = std::move(batch);
                        return;
                    }
                    // Preserve projection order, the first witness and its exact sample count.
                }
                rows[first + i] = components(distinct, [&](const auto& pair) {
                    return physical(a, {pair.first, pair.second}, channel, points, samples_per_cut, offset);
                });
            });
        }
        if (residues_only) return rows;
        std::set<Id> finals;
        for (const auto& version : versions)
            finals.insert(version.front());
        rows.push_back(components(finals, [&](Id id) {
            inventory.final = id;
            return spurious(a, inventory, points, offset + 1, clear);
        }));
        rows.push_back(components(finals, [&](Id id) {
            return energy_check(a, id, bound, points, energy_directions, offset + 2, workers);
        }));
    } catch (const std::exception& error) {
        if (residues_only)
            rows.push_back({"Physical", "Residue screen", unresolved, 0, error.what()});
        else
            for (const auto& kind : {"Physical", "Spurious", "HighEnergy"})
                rows.push_back({kind, "External-kinematics checks", unresolved, 0, error.what()});
    }
    return rows;
}
} // namespace hepcat
