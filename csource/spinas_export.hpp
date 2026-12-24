#pragma once

#include "amp_expression.hpp"
#include "model.hpp"
#include <array>
#include <cstdint>
#include <filesystem>
#include <map>

namespace hepcat {

struct spinas_component {
    std::vector<std::string> particles;
    amp_expression expression;
};

enum class NumericalMethod { Automatic, Compiled, Graph };

enum class spinas_code_style { optimized, readable };

struct spinas_export_options {
    std::string name;
    // Both selections use zero-based positions in the analytic process.
    std::array<std::size_t, 2> incoming{0, 1};
    std::filesystem::path runtime_directory, spinas_directory;
    std::map<std::size_t, int> fixed_helicities;
    bool overwrite = false;
    spinas_code_style code_style = spinas_code_style::optimized;
    // Target bytes of helicity code per compiler unit in large projects. Zero keeps one unit.
    std::size_t compilation_unit_bytes = 512 * 1024;
    // Calls per helicity row. Zero favors polarized use without disabling spin sums.
    std::uint64_t expected_spin_sums = 100000;
    // Optional spin workspace per schedule, in complex or conditioned coefficients.
    // The compiled code generator caps its own schedules at 262144.
    std::size_t max_spin_coefficients = 4194304;
    // Use the external mass shells in soft two-particle channels.
    bool stable_radiation = false;
    NumericalMethod numerical_method = NumericalMethod::Automatic;
    // At this many supplied leaves, prefer a graph regardless of the cost
    // estimate. Automatic can also choose it earlier for costly families.
    std::size_t graph_leaf_threshold = 10000000;
};

// Relative cost estimates for one helicity, excluding common polarized code,
// kinematic setup and color metric. These are planning weights, not measurements.
struct spinas_spin_plan {
    std::string method = "scalar";
    std::size_t workspace_coefficients = 0;
    double scalar_ns = 0, generation_ns = 0, compilation_ns = 0, evaluation_ns = 0;
};

// PDGs and external names are physical, after crossing. All per-leg arrays
// retain analytic order. Helicity rows use zero for a massive or scalar leg.
struct spinas_project {
    std::filesystem::path directory;
    std::string name;
    std::array<std::size_t, 2> incoming;
    std::vector<int> pdgs, spin2, color_dimensions;
    std::vector<std::string> parameter_names, physical_particles;
    std::vector<double> parameter_defaults, mass_defaults;
    std::vector<std::vector<int>> helicities, exact_zero_helicities;
    std::vector<std::size_t> width_parameters;
    std::map<std::string, int> mass_parameter_pdgs;
    // Seed existing DECAY entries even for species absent from this amplitude.
    std::map<std::string, double> particle_width_defaults;
    double normalization = 1, symmetry_factor = 1;
    bool complete_helicities = true;
    bool has_fixed_helicity_spin_sum = false;
    std::vector<spinas_spin_plan> spin_plans; // same order as helicities
    // Full spin sums may reuse certified conjugate rows for real inputs.
    std::vector<std::size_t> conjugate_partners;
    std::vector<std::size_t> integration_multiplicities;
    std::size_t shared_spin_operations = 0;
    NumericalMethod numerical_method = NumericalMethod::Compiled;
};

spinas_project write_spinas_process(const std::filesystem::path& directory, const model& vertices,
                                    const std::vector<spinas_component>& family,
                                    const spinas_export_options& options);

} // namespace hepcat
