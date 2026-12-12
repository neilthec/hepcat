// Export one complete six-point SM family from frozen native expression graphs.
// From the checkout root, with an existing native build in $BUILD, run
//   c++ -O2 -std=c++17 -Icsource tests/benchmarks/export-sm-spin-sum.cpp $BUILD/libhepcat_reduce.a -lgmpxx -lgmp -pthread -o $BUILD/export-sm-spin-sum
//   HEPCAT_SPINAS_DIR=/path/to/spinas $BUILD/export-sm-spin-sum . tests/results/spin-bench /path/to/family/native/*/amplitude.expr
// Supply every labeled helicity, including exact zeros. The first two legs
// are incoming. This measures the exported calculation without reconstructing
// amplitudes or running validation. Set widths to zero in the timing driver.

#include "spinas_export.hpp"
#include "../SM-6-point/expression-archive.hpp"
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>

namespace fs = std::filesystem;
using namespace hepcat;

namespace {
spinas_component load_graph(const model& sm, const fs::path& file, std::size_t components) {
    std::ifstream stream(file);
    if (!stream) throw std::runtime_error("Cannot open " + file.string());
    Algebra arena;
    const auto graph = sm_catalog::read_expression(stream, arena);
    if (graph.particles.size() != 6) throw std::runtime_error("Expected six legs in " + file.string());
    std::size_t required = 1;
    for (std::size_t i = 0; i < graph.particles.size(); ++i) {
        const auto& particle = sm.particle(graph.particles[i]);
        if (particle.mass != graph.masses[i])
            throw std::runtime_error("External mass mismatch in " + file.string());
        if (particle.spin2 == 2 && particle.mass == "0") required *= 2;
    }
    // The exporter can infer permutations. Require explicit input for this benchmark.
    if (required != components)
        throw std::runtime_error("Expected " + std::to_string(required) + " labeled helicity graphs");
    return {graph.particles, amp_expression(arena, graph.root, graph.masses)};
}

std::size_t write_spins(const spinas_project& project) {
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
}

int main(int argc, char** argv) try {
    if (argc < 4)
        throw std::runtime_error("Usage: export-sm-spin-sum CHECKOUT NEW_DIRECTORY FILE.expr [FILE.expr ...]");
    const auto root = fs::canonical(argv[1]);
    const auto output = fs::absolute(argv[2]);
    if (fs::exists(output)) throw std::runtime_error("Output already exists: " + output.string());
    const model sm(root / "models", 1, "SM");
    std::vector<spinas_component> family;
    for (int i = 3; i < argc; ++i) family.push_back(load_graph(sm, argv[i], argc - 3));

    spinas_export_options writer;
    writer.name = "sm6";
    writer.runtime_directory = root / "source/internal/export";
    const auto* spinas = std::getenv("HEPCAT_SPINAS_DIR");
    writer.spinas_directory = spinas && *spinas ? fs::absolute(spinas) : root.parent_path() / "spinas";
    // write_spinas_process also checks species, ordering and duplicate helicities.
    const auto project = write_spinas_process(output, sm, family, writer);
    if (!project.complete_helicities || project.helicities.size() != family.size())
        throw std::runtime_error("Incomplete family after export");
    const auto states = write_spins(project);
    std::cout << family.size() << " graphs, " << states << " spin states in " << project.directory << '\n';
    return 0;
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
