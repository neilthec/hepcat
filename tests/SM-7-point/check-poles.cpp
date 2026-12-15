// Check only the allowed physical denominators of previously frozen graphs.
// Load the full lower-point table once. It is never used for construction.
// hepcat-sm-seven-poles MODELS DATA_DIR [DATA_DIR ...]
#include "../SM-6-point/expression-archive.hpp"
#include "amp_expression.hpp"
#include "model.hpp"
#include <algorithm>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <set>
#include <stdexcept>

int main(int argc, char** argv) try {
    using namespace hepcat;
    namespace fs = std::filesystem;
    if (argc < 3) throw std::invalid_argument("Expected MODELS and at least one data directory");
    const model lower(argv[1], 2, "SM", 6);
    const auto& vertices = lower.vertices();
    if (std::none_of(vertices.begin(), vertices.end(), [](const auto& v) { return v.legs.size() == 6; }))
        throw std::invalid_argument("The pole check needs the six-point model parts");
    std::cout << "graph\tlegs\tnonphysical\tfirst_unrecognized" << std::endl;
    bool passed = true;
    std::set<std::vector<std::string>> seen;
    for (int i = 2; i < argc; ++i) {
        std::set<fs::path> paths;
        for (const auto& file : fs::directory_iterator(fs::path(argv[i]) / "expressions"))
            if (file.path().extension() == ".expr") paths.insert(file.path());
        if (paths.empty()) throw std::invalid_argument("Empty graph directory");
        for (const auto& file : paths) {
            Algebra tree;
            std::ifstream input(file);
            const auto saved = sm_catalog::read_expression(input, tree);
            const auto& legs = saved.particles;
            if (legs.size() != 7 || !seen.insert(legs).second)
                throw std::invalid_argument("Wrong multiplicity or duplicate external state in " + file.string());
            const amp_expression amp(tree, saved.root, saved.masses);
            const auto other = lower.nonphysical_denominators(legs, amp);
            std::cout << file.string() << '\t';
            for (std::size_t k = 0; k < legs.size(); ++k) std::cout << (k ? "," : "") << legs[k];
            std::cout << '\t' << other.size() << '\t' << (other.empty() ? "" : other.front()) << std::endl;
            passed &= other.empty();
        }
    }
    return passed ? 0 : 1;
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 2;
}
