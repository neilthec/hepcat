#include "amplitude.hpp"
#include "color_basis.hpp"
#include "continuations.hpp"
#include "massive_pole_numerators.hpp"
#include "validation_inventory.hpp"
#include "validation_color_polynomial.hpp"

namespace hepcat {

namespace {
enum class contour_set { opposite_helicities, remaining, all };
// All color coefficients use the same deformation. Independent constructive
// cuts, locality and high-energy growth test for a boundary contribution.
std::optional<amp_expression> checked_channel_contour(Algebra& a, const amplitude& process,
        const model& vertices, const std::vector<int>& colors, const validation_detail::cut_inventory& inventory,
        const validation_parameter_points& parameters, size_t workers, size_t& samples,
        contour_set which = contour_set::all) {
    const auto& names = process.particles();
    // Shifting the square spinor of a negative-helicity gauge boson and the
    // angle spinor of a positive one leaves both external helicity factors fixed.
    // Both deformations use null spinors and introduce no inverse external mass.
    std::vector<std::pair<size_t, size_t>> preferred, others;
    const Id zero = a.integer(0);
    for (size_t i = 0; i < names.size(); ++i) {
        if (a.masses()[i] != zero) continue;
        for (size_t j = 0; j < names.size(); ++j) {
            if (i == j) continue;
            const bool opposite = a.masses()[j] == zero && names[i].size() > 2 && names[j].size() > 2 &&
                names[i].compare(names[i].size()-2, 2, ".-") == 0 &&
                names[j].compare(names[j].size()-2, 2, ".+") == 0;
            if (opposite && which != contour_set::remaining) preferred.emplace_back(i, j);
            if (!opposite && which != contour_set::opposite_helicities) others.emplace_back(i, j);
        }
    }
    // For a massless gauge boson and two massive vectors, use the vector as
    // the massive endpoint before dividing by a fermion mass. Keep a null
    // partner first when one exists. The target cuts still select the shift.
    std::vector<int> spins;
    for (const auto& name : names) spins.push_back(vertices.particle(name).spin2);
    if (std::count(spins.begin(), spins.end(), 1) == 2 &&
        std::count(spins.begin(), spins.end(), 2) == 3) {
        int null_vectors = 0;
        for (std::size_t i = 0; i < spins.size(); ++i)
            if (spins[i] == 2 && a.masses()[i] == zero) ++null_vectors;
        if (null_vectors == 1) {
            auto rank = [&](const auto& pair) {
                const auto [i, j] = pair;
                return std::make_pair(spins[i] != 2, a.masses()[j] == zero ? 0 : (spins[j] == 2 ? 1 : 2));
            };
            std::stable_sort(others.begin(), others.end(),
                [&](const auto& x, const auto& y) { return rank(x) < rank(y); });
        }
    }
    preferred.insert(preferred.end(), others.begin(), others.end());
    if (preferred.empty()) return {};
    std::vector<Id> targets;
    for (const auto& cut : inventory.channels) targets.push_back(cut.target);
    const auto basis = decompose_color(a, colors, targets);
    std::vector<std::vector<std::pair<numerator_shell, Id>>> sources(basis.tensors.size());
    for (size_t i = 0; i < sources.size(); ++i)
        for (size_t k = 0; k < targets.size(); ++k)
            if (basis.coefficients[i][k] != a.integer(0))
                sources[i].emplace_back(inventory.channels[k].shell, basis.coefficients[i][k]);
    for (const auto& pair : preferred) {
        const auto i = pair.first, j = pair.second;
        const bool heavy = a.masses()[j] != a.integer(0);
        for (bool square : {false, true}) {
            if (!heavy && !square) continue;
            Algebra trial(&a);
            trial.setKinematics(a.masses(), {});
            std::vector<Id> terms;
            bool available = true;
            for (size_t k = 0; k < sources.size(); ++k) {
                auto separated = [&](const auto& source) {
                    const auto& ls=source.first.legs;
                    return (std::find(ls.begin(),ls.end(),int(i+1)) != ls.end()) !=
                           (std::find(ls.begin(),ls.end(),int(j+1)) != ls.end());
                };
                if (std::none_of(sources[k].begin(), sources[k].end(), separated)) continue;
                auto pieces = heavy
                    ? massive_shifted_channel_continuations(trial, sources[k], i+1, j+1, square)
                    : shifted_channel_continuations(trial, sources[k], i+1, j+1);
                if (pieces.empty()) { available = false; break; }
                terms.push_back(trial.mul({basis.tensors[k], trial.add(std::move(pieces))}));
            }
            if (!available || terms.empty()) continue;
            amp_expression candidate(trial, trial.add(std::move(terms)), process.external_masses());
            auto checks = native_builtin_checks(process, candidate, 4-int(colors.size()),
                parameters, 4, 1, 70314, colors, workers);
            if (checks.empty() || std::any_of(checks.begin(), checks.end(), [](const auto& row) {
                return row.status != check_outcome::pass;
            })) continue;
            for (const auto& row : checks)
                if (row.kind == "Physical") samples += row.samples;
            return candidate;
        }
    }
    return {};
}
} // namespace

bool amplitude::complete_color_rows(const factorization_options* factor, const high_energy_options* energy,
                                    const amp_expression* seed) {
    if (!vertices_model_ || vertices_model_->is_feynman())
        return false;
    std::vector<int> colors;
    int colored_legs = 0, massless_vectors = 0, massive_vectors = 0, colored_massless_vectors = 0, scalar_legs = 0;
    for (const auto& name : particles_) {
        const auto& p = vertices_model_->particle(name);
        colors.push_back(p.color == 3 && name == p.antiname ? -3 : p.color);
        colored_legs += std::abs(p.color) > 1;
        if (p.spin2 == 2) {
            if (p.mass == "0") {
                ++massless_vectors;
                colored_massless_vectors += std::abs(p.color) > 1;
            }
            else ++massive_vectors;
        }
        if (p.spin2 == 0) ++scalar_legs;
    }
    const bool radiative_vectors = massive_vectors && massless_vectors &&
                                   massive_vectors + massless_vectors >= 3;
    const bool colored_radiation = colored_legs >= 4 && !scalar_legs && massless_vectors &&
        std::any_of(masses_.begin(), masses_.end(), [](const auto& mass) { return mass != "0"; });
    const bool try_contour = factor && factor->correction_basis.empty() && particles_.size() == 5 &&
        (references_ == generation_references::automatic || references_ == generation_references::physical) &&
        (radiative_vectors || colored_radiation);
    if (!colored_legs && !try_contour) return false;
    Algebra a;
    std::vector<Id> masses;
    for (const auto& m : masses_)
        masses.push_back(a.parse(m));
    a.setKinematics(std::move(masses), {});
    if (seed && seed->import_masses(a) != a.masses())
        throw std::invalid_argument("high-energy input has different external masses");

    if (try_contour) {
        const amp_expression zero("0", masses_);
        const auto cuts = validation_detail::validation_inventory(a, *this, zero);
        high_energy_options bounded;
        bind_model_parameters(a, a.integer(0), bounded, true, 71);
        size_t samples = 0;
        std::optional<amp_expression> candidate;
        factorization_report local_report;
        bool local_poles = false;
        if (colored_legs == 5 && massless_vectors == 1 && colored_massless_vectors == 1 && !massive_vectors) {
            if (auto root = color_radiation_poles(a, *this, *vertices_model_, cuts, colors, local_report)) {
                amp_expression local(a, *root, masses_);
                const auto checks = native_builtin_checks(*this, local, 4-int(colors.size()),
                    bounded.parameter_points, 4, 1, 70314, colors, factor->workers);
                if (!checks.empty() && std::all_of(checks.begin(), checks.end(), [](const auto &row) {
                    return row.status == check_outcome::pass;
                })) {
                    candidate = std::move(local);
                    local_poles = true;
                    for (const auto &row : checks)
                        if (row.kind == "Physical") samples += row.samples;
                }
            }
        }
        // With a massive gauge boson and two radiated gauge bosons the raw
        // cubic x factors can introduce inverse light-fermion masses. Resolve
        // these on their own cuts before choosing a deformation.
        const bool resolve_first = massive_vectors == 1 && massless_vectors == 2 &&
            std::count_if(particles_.begin(), particles_.end(), [&](const auto& leg) {
                return vertices_model_->particle(leg).spin2 == 1;
            }) == 2;
        if (!candidate && !resolve_first)
            candidate = checked_channel_contour(a, *this, *vertices_model_, colors, cuts, bounded.parameter_points,
                                                factor->workers, samples, contour_set::opposite_helicities);
        // On the cubic shell Schouten and the Dirac equations can remove a
        // spurious inverse charged-particle mass. Use these numerators only
        // to propose a continuation. Every check uses the original products.
        if (!candidate && channels_model_ && channels_generated_ && (radiative_vectors || !colored_massless_vectors) &&
            std::all_of(products_.begin(), products_.end(), [](const auto& row) { return row.generated_; })) {
            amplitude alternate(particles_, *vertices_model_, *channels_model_, generation_references::physical);
            alternate.generate_rows(false, true, false, factor->workers, true, true);
            auto resolved = validation_detail::validation_inventory(a, alternate, zero);
            const bool changed = resolved.channels.size() == cuts.channels.size() &&
                !std::equal(resolved.channels.begin(), resolved.channels.end(), cuts.channels.begin(),
                            [](const auto& x, const auto& y) {
                                return x.propagator == y.propagator && x.target == y.target;
                            });
            if (changed)
                candidate = checked_channel_contour(a, *this, *vertices_model_, colors, resolved, bounded.parameter_points,
                                                    factor->workers, samples);
        }
        if (!candidate)
            candidate = checked_channel_contour(a, *this, *vertices_model_, colors, cuts, bounded.parameter_points,
                                                factor->workers, samples, resolve_first ? contour_set::all : contour_set::remaining);
        if (candidate) {
            completed_ = std::move(candidate);
            construction_.reset();
            high_energy_result_.reset();
            before_final_reduction_.reset();
            report_ = local_poles ? local_report : factorization_report{};
            report_.route = local_poles ? "ColorRadiationPoleNumerators"
                : (colored_legs ? "ColorShiftedChannelSum" : "ModelCheckedVectorShift");
            report_.channels = cuts.channels.size();
            report_.validation_samples += samples;
            return true;
        }
    }
    if (!colored_legs) return false;
    std::vector<Id> roots;
    for (const auto* rows : {&diagrams_, &products_})
        for (const auto& row : *rows) {
            roots.push_back(row.expression.import_into(a));
            roots.push_back(row.expression.import_into(a, true));
        }
    if (seed)
        roots.push_back(seed->import_into(a));
    const auto& corrections = factor ? factor->correction_basis : energy->correction_basis;
    for (const auto& correction : corrections)
        roots.push_back(a.parse(correction));
    validation_detail::color_polynomial pieces(a);
    if (std::none_of(roots.begin(), roots.end(), [&](Id x) { return pieces.contains_color(x); }))
        return false;

    const bool order_vector_ends = particles_.size() > 4 &&
        std::all_of(particles_.begin(), particles_.end(), [&](const std::string& name) {
            const auto& p = vertices_model_->particle(name);
            return p.mass == "0" && p.spin2 == 2 && p.color == 8;
        });
    auto decomposition = decompose_color(a, colors, roots, order_vector_ends);
    std::vector<Id> answers, originals;
    factorization_report fr;
    high_energy_report hr;
    fr.route = hr.route = "ColorCoefficients";
    hr.bound = energy && energy->energy_bound ? *energy->energy_bound : 4 - int(masses_.size());
    hr.exhaustive_spin = true;
    const Id zero = a.integer(0);
    for (std::size_t i = 0; i < decomposition.tensors.size(); ++i) {
        const auto& c = decomposition.coefficients[i];
        amplitude partial(masses_);
        partial.vertices_model_ = vertices_model_;
        partial.channels_model_ = channels_model_;
        partial.particles_ = particles_;
        partial.references_ = references_;
        partial.diagrams_generated_ = partial.channels_generated_ = true;
        std::size_t pos = 0;
        for (const auto& row : diagrams_) {
            if (c[pos] != zero || c[pos + 1] != zero)
                partial.add_prepared_diagram(a.format(c[pos]), row.shells, a.format(c[pos + 1]));
            pos += 2;
        }
        for (const auto& row : products_) {
            partial.add_prepared_factorization_product(a.format(c[pos]), row.shells.at(0),
                                                       a.format(c[pos + 1]));
            pos += 2;
        }
        Id scalar_seed = seed ? c[pos++] : zero;
        std::vector<std::string> scalar_corrections;
        for (; pos < c.size(); ++pos)
            if (c[pos] != zero)
                scalar_corrections.push_back(a.format(c[pos]));
        if (factor) {
            auto opts = *factor;
            opts.correction_basis = std::move(scalar_corrections);
            auto& result = partial.complete_factorization(opts);
            answers.push_back(a.mul({decomposition.tensors[i], result.import_into(a)}));
            const auto& part = partial.last_factorization();
            fr.channels = std::max(fr.channels, part.channels);
            fr.workers = std::max(fr.workers, part.workers);
            fr.candidates += part.candidates;
            fr.rank += part.rank;
            fr.training_samples += part.training_samples;
            fr.validation_samples += part.validation_samples;
        } else {
            auto opts = *energy;
            opts.correction_basis = std::move(scalar_corrections);
            amp_expression input("0", masses_);
            input.set_from(a, scalar_seed);
            const auto& result = partial.complete_energy_components(input, opts);
            answers.push_back(a.mul({decomposition.tensors[i], result.import_into(a)}));
            originals.push_back(
                a.mul({decomposition.tensors[i], partial.before_final_reduction_->import_into(a)}));
            const auto& part = partial.last_high_energy();
            hr.workers = std::max(hr.workers, part.workers);
            hr.validation_spin_states = std::max(hr.validation_spin_states, part.validation_spin_states);
            hr.exhaustive_spin &= part.exhaustive_spin;
            hr.candidates += part.candidates;
            hr.rank += part.rank;
            hr.validation_samples += part.validation_samples;
            hr.training_samples += part.training_samples;
            if (part.free_coefficients)
                hr.free_coefficients = hr.free_coefficients.value_or(0) + *part.free_coefficients;
        }
    }
    amp_expression result("0", masses_);
    result.set_from(a, a.add(std::move(answers)));
    construction_.reset();
    if (factor) {
        completed_ = std::move(result);
        high_energy_result_.reset();
        before_final_reduction_.reset();
        report_ = std::move(fr);
    } else {
        amp_expression before("0", masses_);
        before.set_from(a, a.add(std::move(originals)));
        hr.nodes_before_final_reduction = before.leaf_count();
        hr.nodes_after_final_reduction = result.leaf_count();
        before_final_reduction_ = std::move(before);
        high_energy_result_ = std::move(result);
        high_energy_report_ = std::move(hr);
    }
    return true;
}
} // namespace hepcat
