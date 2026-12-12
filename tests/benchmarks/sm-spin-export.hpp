// Export a full six-point family for sm-spin-sum.cpp in physical spin order.
#pragma once

#include "spinas_export.hpp"
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <stdexcept>

namespace spin_bench {
namespace fs = std::filesystem;

inline std::size_t helicity_count(const hepcat::model& sm, const std::vector<std::string>& legs) {
    if (legs.size() != 6)
        throw std::runtime_error("Expected six external legs");
    std::size_t required = 1;
    for (const auto& leg : legs) {
        const auto& p = sm.particle(leg);
        if (p.spin2 == 2 && p.mass == "0")
            required *= 2;
    }
    return required;
}

inline std::size_t write_spins(const hepcat::spinas_project& project) {
    std::ofstream out(project.directory / "benchmark-spins.tsv");
    out.exceptions(std::ios::badbit | std::ios::failbit);
    // This includes initial spin and color averages and final-state symmetry.
    out << std::setprecision(18) << project.normalization << '\n';
    std::size_t states = 0;
    for (auto spins : project.helicities) {
        // Use the exporter's crossed helicities for all massless legs, including
        // chiral neutrinos. Only the massive projections remain to be filled.
        const auto expand = [&](auto& self, std::size_t i) -> void {
            if (i == spins.size()) {
                for (std::size_t j = 0; j < spins.size(); ++j)
                    out << spins[j] << (j + 1 == spins.size() ? '\n' : ' ');
                ++states;
            } else if (project.mass_defaults[i] == 0) {
                self(self, i + 1);
            } else {
                for (int s = -project.spin2[i]; s <= project.spin2[i]; s += 2) {
                    spins[i] = s;
                    self(self, i + 1);
                }
            }
        };
        expand(expand, 0);
    }
    out.close();
    return states;
}

inline std::size_t write_family(const fs::path& root, const fs::path& output, const hepcat::model& sm,
                                const std::vector<hepcat::spinas_component>& family) {
    // No inferred permutations. Supply even the exactly vanishing amplitudes.
    if (family.empty() || family.size() != helicity_count(sm, family.front().particles))
        throw std::runtime_error("Supply every labeled helicity for the family");
    hepcat::spinas_export_options writer;
    writer.name = "sm6";
    writer.runtime_directory = root / "source/internal/export";
    const auto* spinas = std::getenv("HEPCAT_SPINAS_DIR");
    writer.spinas_directory = spinas && *spinas ? fs::absolute(spinas) : root.parent_path() / "spinas";
    // write_spinas_process also checks species, ordering and duplicate helicities.
    const auto project = hepcat::write_spinas_process(output, sm, family, writer);
    if (!project.complete_helicities || project.helicities.size() != family.size())
        throw std::runtime_error("Incomplete family after export");
    return write_spins(project);
}
} // namespace spin_bench
