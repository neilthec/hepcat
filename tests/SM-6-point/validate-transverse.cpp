// Build hepcat-sm-six-transverse from tests/SM-6-point, then run, for example,
// hepcat-sm-six-transverse /path/to/hepcat 48 W+ W- Z h h h
// The two constructive predictions are frozen before loading the Feynman model.
#include "amplitude.hpp"
#include "ordered_shift.hpp"
#include "validation_feynman.hpp"
#include "validation_precision_parameters.hpp"

#include <algorithm>
#include <chrono>
#include <filesystem>
#include <iomanip>
#include <iostream>

using namespace hepcat;
using namespace hepcat::validation;

namespace {
real relative(complex x, complex y) {
    const real magnitude = std::max(std::abs(x), std::abs(y));
    return magnitude == 0 ? 0 : std::abs(x - y) / magnitude;
}
}

int main(int argc, char** argv) try {
    if (argc < 8) {
        std::cerr << "Usage: hepcat-sm-six-transverse CHECKOUT POINTS LEG1 ... LEGN\n";
        return 1;
    }
    const std::filesystem::path root = argv[1];
    std::size_t consumed = 0;
    const auto count = std::stoul(argv[2], &consumed);
    if (!count || std::string(argv[2]).front() == '-' || consumed != std::string(argv[2]).size())
        throw std::invalid_argument("expected a positive point count");
    const std::vector<std::string> legs(argv + 3, argv + argc);
    const model vertices(root/"models", 1, "SM"), lower(root/"models", 2, "SM");
    amplitude process(legs, vertices, lower);
    const ordered_shift_evaluator prediction(process, {}, 2);
    const auto values = model_parameters(vertices);
    Algebra algebra;
    std::vector<Id> mass_symbols;
    std::vector<real> masses;
    for (const auto& name : process.external_masses()) {
        const auto mass = algebra.parse(name);
        mass_symbols.push_back(mass);
        masses.push_back(evaluate_scalar(algebra, mass, values).real());
    }
    algebra.setKinematics(mass_symbols, {});
    std::cout << "Signed channels " << prediction.channels() << '\n';
    constexpr std::uint64_t first_seed = 2227;
    constexpr real tolerance = 1e-6L;
    std::vector<complex> frozen;
    real worst_shift = 0;
    const auto start = std::chrono::steady_clock::now();
    for (std::size_t i = 0; i < count; ++i) {
        const auto seed = first_seed+i;
        auto p = sample_point(masses, seed);
        const auto x = prediction(p, 581);
        p.change_references(seed + 1981);
        const auto y = prediction(p, 877);
        const real error = relative(x, y);
        if (!std::isfinite(error) || error > tolerance) {
            std::cerr << "FAIL shift/reference independence, seed " << seed << " first " << x
                      << " second " << y << " relative " << error << '\n';
            return 2;
        }
        worst_shift = std::max(worst_shift, error);
        frozen.push_back(x);
    }
    const auto seconds = std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
    std::cout << "Frozen " << count << " predictions, max shift/reference residual " << worst_shift
              << ", seconds per evaluation " << seconds / (2*count) << std::endl;

    const model rules(root/"tests"/"reference-models"/"calchep", 1, "SM");
    process.set_feynman_model(rules);
    process.generate_feynman_diagrams(2);
    std::vector<Id> diagrams;
    for (const auto& row : process.feynman_diagrams())
        diagrams.push_back(algebra.factorSum(feynman_to_spinors(algebra, validation_detail::import_expression(algebra,row.expression))));
    const auto parameters = model_parameters(rules);
    const auto precise_parameters = precise_model_parameters(rules);
    const expression_evaluator reference(algebra, algebra.add(diagrams), parameters, {}, &precise_parameters);
    std::size_t replays = 0;
    real worst_native = 0, worst_final = 0;
    for (std::size_t i = 0; i < count; ++i) {
        const auto seed = first_seed+i;
        const auto p = sample_point(masses, seed);
        auto expected = reference(p);
        const auto raw_error = relative(expected, frozen[i]);
        worst_native = std::max(worst_native, raw_error);
        auto error = raw_error;
        if (error > tolerance || !std::isfinite(error)) {
            ++replays;
            expected = reference.precise(p);
            error = relative(expected, frozen[i]);
            std::cout << "Signed precision replay, seed " << seed << ", raw " << raw_error
                      << ", replay " << error << '\n';
        }
        if (!std::isfinite(error) || error > tolerance) {
            std::cerr << "FAIL signed amplitude, seed " << seed << ", prediction " << frozen[i]
                      << ", independent " << expected << ", relative " << error << '\n';
            return 2;
        }
        worst_final = std::max(worst_final, error);
    }
    std::cout << "PASS signed " << count << ", maximum raw " << worst_native << ", precision replays "
              << replays << ", maximum after replay " << worst_final << std::endl;
    return 0;
} catch (const std::exception& error) {
    std::cerr << error.what() << '\n';
    return 1;
}
