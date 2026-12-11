#include "amplitude.hpp"
#include "color_basis.hpp"
#include "four_point_numerators.hpp"
#include "high_energy_chart.hpp"
#include "model_expression.hpp"
#include "pole_fit.hpp"

#include <algorithm>
#include <array>
#include <map>

namespace hepcat {
namespace {
// A single numerator times a rational coefficient. Any component of the
// conserved chart can determine the coefficient, which must fit all four.
using components = std::array<mpq_class,4>;
struct direction {
    Id root;
    std::optional<mpq_class> scale;
};

bool matches(direction& term, const components& value, const components& target) {
    if (!term.scale) {
        for (unsigned k = 0; k < value.size(); ++k)
            if (value[k] != 0) {
                term.scale = target[k] / value[k];
                break;
            }
    }
    if (!term.scale || *term.scale == 0) return false;
    for (unsigned k = 0; k < value.size(); ++k)
        if (target[k] != *term.scale * value[k]) return false;
    return true;
}

// Try only zero-insertion monomials; an exhausted budget leaves the original
// color coefficient in place. Most alternatives die on the first generic spin.
std::optional<Id> simple_coefficient(Algebra& a, const model& vertices, Id target,
                                     const std::vector<Id>& poles) {
    auto forms = four_point_numerators(a,target,poles,{},0);
    if (forms.empty() || forms.size() > 64) return {};
    std::vector<direction> live;
    for (auto term : forms) live.push_back({term,{}});
    forms.push_back(target);
    // Vary each independent model input as well as the external kinematics.
    // This prevents absorbing a coupling or a mass into a fitted constant.
    auto parameters = pole_fit::model_points(a,vertices,forms,{109,557},true);
    if (parameters.empty()) return {};
    std::uint64_t seed = 937123;
    for (const auto& point : parameters) {
        unsigned checked = 0;
        for (unsigned draw = 0; checked < 2 && draw < 12; ++draw) {
            std::vector<Id> roots{target};
            for (const auto& term : live) roots.push_back(term.root);
            std::vector<components> values;
            try { values = external_point_components(a,roots,seed++,point); }
            catch (const residue_singular&) { continue; }
            if (std::all_of(values[0].begin(),values[0].end(),[](const auto& v){return v == 0;})) continue;
            std::vector<direction> kept;
            for (std::size_t i = 0; i < live.size(); ++i)
                if (matches(live[i],values[i+1],values.front())) kept.push_back(std::move(live[i]));
            if (kept.empty()) return {};
            live = std::move(kept);
            ++checked;
        }
        if (checked < 2) return {};
    }
    Id winner = target;
    for (const auto& term : live) {
        Id candidate = a.mul({a.exact(*term.scale),term.root});
        candidate = collect_parameter_monomials(a,candidate);
        if (a.cost(candidate) < a.cost(winner)) winner = candidate;
    }
    return winner == target ? std::nullopt : std::optional<Id>(winner);
}
} // namespace

std::optional<amp_expression> amplitude::compact_sewn_numerator(const amp_expression& seed) const {
    if (particles_.size() != 4 || references_ == generation_references::keep ||
        references_ == generation_references::cyclic) return {};
    // Two massless vectors with matching chirality can share their two
    // external brackets. Try this cheap class of spin weights before more
    // general numerators that would require a multi-term fit.
    int positive = 0, negative = 0;
    std::vector<int> colors;
    for (const auto& leg : particles_) {
        const auto& p = vertices_model_->particle(leg);
        colors.push_back(p.color == 3 && leg == p.antiname ? -3 : p.color);
        if (p.mass == "0" && p.spin2 == 2) {
            positive += leg.back() == '+';
            negative += leg.back() == '-';
        }
    }
    if (!((positive == 2 && negative == 0) || (negative == 2 && positive == 0)) ||
        seed.complexity() <= 1) return {};
    Algebra a;
    a.setKinematics(seed.import_masses(a),{});
    const auto inventory = validation_detail::validation_inventory(a,*this,seed,false);
    std::vector<Id> poles;
    for (const auto& channel : inventory.channels)
        if (channel.supplied || channel.in_model) poles.push_back(channel.propagator);
    if (poles.size() < 2 || poles.size() > 3) return {};
    auto basis = decompose_color(a,colors,{inventory.final});
    std::vector<Id> terms;
    bool changed = false;
    for (std::size_t i = 0; i < basis.tensors.size(); ++i) {
        Id initial = basis.coefficients[i][0];
        auto compact = simple_coefficient(a,*vertices_model_,initial,poles);
        changed |= compact.has_value();
        terms.push_back(a.mul({basis.tensors[i],compact.value_or(initial)}));
    }
    if (!changed) return {};
    amp_expression result(a,a.add(std::move(terms)),masses_);
    if (result.complexity() >= seed.complexity() || result.leaf_count() > seed.leaf_count()) return {};
    return result;
}

void amplitude::polish_sewn_poles(const high_energy_options& options) {
    if (particles_.size() != 4 || !high_energy_result_ || high_energy_result_->complexity() <= 1)
        return;
    auto& current = *high_energy_result_;
    if (!vertices_model_->functions().empty()) {
        Algebra a;
        a.setKinematics(current.import_masses(a),{});
        const Id initial = current.import_into(a);
        const Id root = contract_model_couplings(a,initial,*vertices_model_);
        if (root != initial) {
            amp_expression compact(a,root,masses_);
            if (compact.complexity() <= current.complexity() && compact.leaf_count() < current.leaf_count()) {
                current = std::move(compact);
                report_.route += "+ModelCouplingReduction";
                high_energy_report_.route += "+ModelCouplingReduction";
                high_energy_report_.nodes_after_final_reduction = current.leaf_count();
            }
        }
    }
    // Different exchanged masses at the same external cut can leave repeated
    // currents with different scalar coefficients. Fit the physical one-pole
    // numerators only where the existing fermion tensor basis applies.
    std::map<std::vector<int>,std::string> exchanged_masses;
    bool repeated_cut = false;
    for (const auto& product : products_) {
        if (product.shells.size() != 1) continue;
        const auto& cut = product.shells.front();
        auto [it, inserted] = exchanged_masses.emplace(cut.legs,cut.mass);
        if (!inserted && it->second != cut.mass) { repeated_cut = true; break; }
    }
    if (!repeated_cut) return;
    const auto before = current.complexity();
    const auto original = before_final_reduction_;
    try {
        compact_four_point_fermion_poles(options);
    } catch (const std::runtime_error&) {
        // The optional residue fit can exhaust its local basis or chart.
    } catch (const std::invalid_argument&) {
        // The model need not supply the exact parameter probes for this fit.
    } catch (const std::length_error&) {
        // Preserve the already checked result when the optional basis is too large.
    }
    if (high_energy_result_->complexity() < before) {
        if (original) {
            before_final_reduction_ = original;
            high_energy_report_.nodes_before_final_reduction = original->leaf_count();
        }
        report_.route += "+CompactFermionPoles";
        high_energy_report_.route += "+CompactFermionPoles";
    }
}
} // namespace hepcat
