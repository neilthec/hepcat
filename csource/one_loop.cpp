#include "one_loop.hpp"
#include "loop_sewing.hpp"
#include "sm_loop_selectors.hpp"
#include "sm_loop_project.hpp"
#include "sm_loop_monte_carlo.hpp"
#include <algorithm>
#include <fstream>
#include <sstream>
#include <stdexcept>

namespace hepcat {
namespace {
constexpr auto color_zero = "single-adjoint-color-exclusion";

std::string field(const std::string& species) {
    return species == "A" || species == "G" ? species + ".+" : species;
}
// The four-point clients use linear vector bases except for the
// gluon-lepton amplitude, which uses circular gluon polarizations.
std::vector<std::string> basis(const model& sm, const std::vector<std::string>& order,
                               const std::string& key) {
    std::vector<std::string> choices;
    if (order.size() != 4 || key == color_zero) return choices;
    for (std::size_t i = 0; i < order.size(); ++i) {
        const auto& leg = order[i];
        const auto& p = sm.particle(field(leg));
        if (!p.spin2) choices.emplace_back("h");
        else if (p.spin2 == 1) {
            if (p.mass != "0") choices.emplace_back("+-");
            else choices.emplace_back((leg == p.name) == (i < 2) ? "-" : "+");
        } else if (key.rfind("gluonlepton.", 0) == 0) choices.emplace_back("+-");
        else {
            std::string axes = i < 2 ? "xy" : "ty";
            if (p.mass != "0") axes += 'L';
            choices.push_back(axes);
        }
    }
    return choices;
}
} // namespace

std::string loop_projection::with_spin(const std::string& spin) const {
    if (spin.size() != 4 || spin_basis.size() != 4)
        throw std::invalid_argument("Select four spins on a four-point coefficient");
    for (std::size_t i = 0; i < 4; ++i)
        if (spin_basis[i].find(spin[i]) == std::string::npos)
            throw std::invalid_argument("Invalid spin on leg " + std::to_string(i+1) +
                                        ". Choose from " + spin_basis[i]);
    std::istringstream input(key);
    std::vector<std::string> parts;
    for (std::string part; std::getline(input,part,'.');) parts.push_back(part);
    const auto& family = parts.front();
    if (family == "hhhh") return key;
    if (family == "bosonpair" || family == "gluonquark" || family == "neutrinoboson") {
        parts.at(3) = spin.substr(0,2);
        if (family != "neutrinoboson") parts.at(4) = spin.substr(2);
    } else {
        const bool two_fields = family == "quarkpair" || family == "quarkcurrent" || family == "quarktransfer" || family == "weaktransfer" ||
            family == "bosontransfer" || family == "gluontransfer" || family == "quarkleptons" ||
            family == "leptonic" || family == "semileptonic" || family == "gluonpair" ||
            family == "neutralpair" || family == "neutraltransfer" ||
            family == "exchangepair" || family == "ewpair";
        parts.at(family == "fourgluon" ? 1 : two_fields ? 3 : 2) = spin;
    }
    std::string result = parts.front();
    for (std::size_t j=1; j<parts.size(); ++j) result += "." + parts[j];
    return result;
}

one_loop_amplitude construct_one_loop(const std::vector<std::string>& particles, const model& sm, loop_order mode) {
    if (mode == loop_order::initial_pair) {
        if (particles.size() != 4)
            throw std::invalid_argument("The initial-pair option requires four all-incoming species.");
        const auto physical = sm_loop::integration_legs(sm, particles, mode);
        if (physical.empty())
            throw std::invalid_argument("No default integration host is available for this family.");
        if (!std::is_permutation(particles.begin(), particles.begin()+2, physical.begin()))
            throw std::invalid_argument("The integration beams differ from the first two labels.");
    }
    return one_loop_amplitude(particles, sm, mode);
}

one_loop_amplitude::one_loop_amplitude(const std::vector<std::string>& legs, const model& sm, loop_order mode)
    : order_(mode), model_(sm), particles_(legs) {
    const auto selectors = sm_loop_all_projections(sm, legs, mode);
    loop_sewing::species fields;
    unsigned adjoints = 0, colored = 0;
    for (const auto& leg : legs) {
        fields.push_back(field(leg));
        const auto color = sm.particle(fields.back()).color;
        adjoints += color == 8;
        colored += color != 1;
    }
    // Count all amputated products, including composite branches. A vanishing
    // proper vertex alone does not exclude a loop-induced scattering.
    loop_sewing::planner plan(sm);
    if (!plan.for_each_configuration(fields, [&](const loop_sewing::configuration& item) {
            ++products_;
            proper_ += item.branches.empty();
            return true;
        }))
        throw std::runtime_error("Incomplete one-loop sewing traversal");
    if (!products_ && !(adjoints == 1 && colored == 1))
        throw std::invalid_argument("No amputated one-loop family for these model particles");

    for (const auto& key : selectors) {
        auto order = sm_loop_formula_legs(sm, legs, key, mode);
        if (!std::is_permutation(order.begin(), order.end(), legs.begin(), legs.end()))
            throw std::logic_error("Inconsistent external particles for " + key);
        projections_.push_back({key, order, basis(sm, order, key)});
    }
    if (projections_.empty()) {
        if (legs.size() != 4 || adjoints != 1 || colored != 1)
            throw std::invalid_argument("No supported symbolic projection for these particles");
        projections_.push_back({color_zero, legs, {}});
    }
}

sm_loop::coefficient one_loop_amplitude::symbolic(std::size_t index) const {
    const auto& projection = projections_.at(index);
    if (projection.key != color_zero) return sm_loop::sew_coefficient(model_, projection.key);
    std::vector<std::string> masses;
    for (const auto& leg : particles_) masses.push_back(model_.particle(field(leg)).mass);
    return {amp_expression("0", masses), false};
}

sm_loop::coefficient one_loop_amplitude::symbolic(const std::string& key) const {
    for (std::size_t i = 0; i < projections_.size(); ++i)
        if (projections_[i].key == key) return symbolic(i);
    throw std::invalid_argument("Projection does not belong to this one-loop family: " + key);
}

sm_loop::coefficient one_loop_amplitude::symbolic(std::size_t i, const std::string& spin) const {
    return sm_loop::sew_coefficient(model_, projections_.at(i).with_spin(spin));
}

void one_loop_amplitude::write_formulas(const std::filesystem::path& dir) const {
    namespace fs = std::filesystem;
    if (dir.empty() || (fs::exists(dir) && (!fs::is_directory(dir) || !fs::is_empty(dir))))
        throw std::invalid_argument("Choose an empty directory for the symbolic coefficients");
    fs::create_directories(dir);
    auto save = [&](const std::string& name, const std::string& text) {
        std::ofstream file;
        file.exceptions(std::ios::failbit | std::ios::badbit);
        file.open(dir / name);
        file << text << '\n';
        file.close();
    };
    std::string index = "projection\tall_incoming";
    for (const auto& p : projections_) {
        const auto x = symbolic(p.key);
        save(p.key + ".wl", x.mathematica());
        save(p.key + ".tex", x.latex());
        index += "\n" + p.key + "\t";
        for (const auto& leg : p.incoming) index += leg + " ";
    }
    save("projections.tsv", index);
}

void one_loop_amplitude::write_spinas(const std::filesystem::path& dir) const {
    write_sm_loop_project(model_, particles_, dir, order_);
    sm_loop::write_monte_carlo(model_, particles_, dir, order_);
}
} // namespace hepcat
