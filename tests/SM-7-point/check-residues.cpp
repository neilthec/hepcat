// Independently check an archive directory with the complete lower amplitudes.
// hepcat-sm-seven-residues MODELS FROZEN_DATA NEW_OUTPUT SEED WORKERS [STATE]
// The reference comparisons in construct.cpp are separate from this command.
#include "hepcat.hpp"
#include "../SM-6-point/expression-archive.hpp"
#include "../SM-6-point/runner-output.hpp"

#include <algorithm>
#include <charconv>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <set>
#include <stdexcept>
#include <string_view>
#include <vector>

namespace {
unsigned number(std::string_view input) {
    unsigned n = 0;
    auto end = input.data() + input.size();
    auto result = std::from_chars(input.data(), end, n);
    if (result.ec != std::errc{} || result.ptr != end) throw std::invalid_argument("Expected an unsigned integer");
    return n;
}
} // namespace

int main(int argc, char** argv) try {
    using namespace hepcat;
    namespace fs = std::filesystem;
    if (argc != 6 && argc != 7) throw std::invalid_argument("Expected MODELS FROZEN_DATA NEW_OUTPUT SEED WORKERS [STATE]");
    const fs::path input = fs::path(argv[2]) / "expressions", output = argv[3];
    validation_options options;
    options.points = 100000;
    options.seed = number(argv[4]);
    options.workers = number(argv[5]);
    if (!options.workers || !fs::create_directories(output)) throw std::invalid_argument("Use positive workers and a fresh output");
    std::set<unsigned> states;
    if (argc == 7) states.insert(number(argv[6]));
    else for (const auto& entry : fs::directory_iterator(input))
        if (entry.path().extension() == ".expr") states.insert(number(entry.path().stem().string()));
    if (states.empty()) throw std::invalid_argument("No frozen states");
    const model cubic(argv[1], 1, "SM", 3), lower(argv[1], 2, "SM", 6);
    if (std::none_of(lower.vertices().begin(), lower.vertices().end(),
                     [](const auto& v) { return v.legs.size() == 6; }))
        throw std::invalid_argument("Missing six-point amplitudes");
    std::vector<std::string> family;
    bool ok = true;
    for (auto state : states) {
        const auto file = input / (std::to_string(state) + ".expr");
        Algebra algebra;
        std::ifstream stream(file);
        auto graph = sm_catalog::read_expression(stream, algebra);
        if (graph.particles.size() != 7) throw std::runtime_error("Wrong archive multiplicity");
        // Match the state numbering used by construct.cpp. A missing file
        // must not silently turn a family check into a single-state check.
        auto names = graph.particles;
        unsigned count = 1, mask = 0;
        for (auto& name : names) {
            const auto& particle = cubic.particle(name);
            if (particle.spin2 != 2 || particle.mass != "0") continue;
            const auto suffix = name.substr(name.size() - 2);
            if (suffix == ".-") mask |= count;
            else if (suffix != ".+") throw std::runtime_error("Unlabeled massless vector");
            name.resize(name.size() - 2);
            count *= 2;
        }
        if (family.empty()) family = names;
        if (names != family || mask != state || (argc == 6 && states.size() != count))
            throw std::runtime_error("Missing or mismatched helicity states");
        std::cout << "Checking " << file.string() << std::endl;
        const amp_expression candidate(algebra, graph.root, graph.masses);
        amplitude test(graph.particles, cubic, lower);
        const auto report = test.validate(candidate, options);
        const auto folder = output / std::to_string(state);
        fs::create_directory(folder);
        sm_six::save_checks(folder, report);
        std::set<std::string> required{"Reference","Physical","HighEnergy","Spurious"};
        for (const auto& line : report.checks)
            if (line.status == check_outcome::pass) required.erase(line.kind);
        const bool pass = report.passed() && required.empty() && report.skipped_residues.empty();
        std::cout << "State " << state << (pass ? " PASS" : " REVIEW") << std::endl;
        ok &= pass;
    }
    return ok ? 0 : 1;
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 2;
}
