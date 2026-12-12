// Export one complete six-point SM family from frozen native expression graphs.
// From the checkout root, with an existing native build in $BUILD, run
//   c++ -O2 -std=c++17 -Icsource tests/benchmarks/export-sm-spin-sum.cpp $BUILD/libhepcat_reduce.a -lgmpxx -lgmp -pthread -o $BUILD/export-sm-spin-sum
//   HEPCAT_SPINAS_DIR=/path/to/spinas $BUILD/export-sm-spin-sum . tests/results/spin-bench /path/to/family/native/*/amplitude.expr
// Supply every labeled helicity, including exact zeros. The first two legs
// are incoming. This measures the exported calculation without reconstructing
// amplitudes or running validation. Set widths to zero in the timing driver.

#include "sm-spin-export.hpp"
#include "../SM-6-point/expression-archive.hpp"
#include <filesystem>
#include <fstream>
#include <iostream>
#include <stdexcept>

namespace fs = std::filesystem;
using namespace hepcat;

namespace {
spinas_component load_graph(const model& sm, const fs::path& file) {
    std::ifstream stream(file);
    if (!stream) throw std::runtime_error("Cannot open " + file.string());
    Algebra arena;
    const auto graph = sm_catalog::read_expression(stream, arena);
    if (graph.particles.size() != 6) throw std::runtime_error("Expected six legs in " + file.string());
    for (std::size_t i = 0; i < graph.particles.size(); ++i) {
        const auto& particle = sm.particle(graph.particles[i]);
        if (particle.mass != graph.masses[i])
            throw std::runtime_error("External mass mismatch in " + file.string());
    }
    return {graph.particles, amp_expression(arena, graph.root, graph.masses)};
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
    for (int i = 3; i < argc; ++i) family.push_back(load_graph(sm, argv[i]));

    const auto states = spin_bench::write_family(root, output, sm, family);
    std::cout << family.size() << " graphs, " << states << " spin states in " << output << '\n';
    return 0;
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
