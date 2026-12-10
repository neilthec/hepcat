// Explicit six-point integration regression. Compile with the native CMake target
// check_six_point_local_blocks, then run that target's executable with the models directory.
#include "hepcat.hpp"

#include <algorithm>
#include <iostream>
#include <stdexcept>
#include <vector>

int main(int argc, char** argv) try {
    if (argc != 2) throw std::invalid_argument("Pass the constructive models directory");
    const hepcat::model vertices(argv[1], 1, "SM"), lower(argv[1], 2, "SM");
    hepcat::amplitude process({"W+", "W-", "Z", "h", "h", "h"}, vertices, lower);
    hepcat::construct_options options;
    options.workers = 2;
    options.validation.points = 10000;
    options.validation.seed = 127319;
    const auto& expression = process.construct(options);
    const auto& validation = process.last_construction().validation;
    const auto physical = std::count_if(validation.checks.begin(), validation.checks.end(), [](const auto& test) {
        return test.kind == "Physical" && test.status == hepcat::check_outcome::pass;
    });
    if (process.last_factorization().route != "LocalLowerPointRemainders" ||
        physical != 25 || !validation.passed() || expression.leaf_count() <= 1)
        throw std::runtime_error("Failed the six-point lower-amplitude reconstruction regression");
    std::cout << "Passed all " << physical << " physical residues and the fixed-angle test at six points.\n";
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
