// Build hepcat-sm-six-transverse from tests/SM-6-point, then run, for example,
// hepcat-sm-six-transverse /path/to/hepcat 48 W+ W- Z h h h
// The two constructive predictions are frozen before loading the Feynman model.
#include "amplitude.hpp"
#include "ordered_shift.hpp"
#include "residue.hpp"
#include "validation_feynman.hpp"
#include "validation_precision_parameters.hpp"

#include <algorithm>
#include <charconv>
#include <chrono>
#include <limits>
#include <filesystem>
#include <iomanip>
#include <iostream>

using namespace hepcat;
using namespace hepcat::validation;

namespace {
std::uint64_t integer(std::string_view name, std::string_view text) {
    std::uint64_t x;
    const auto end = text.data() + text.size();
    auto r = std::from_chars(text.data(), end, x);
    if (r.ec != std::errc{} || r.ptr != end)
        throw std::invalid_argument("Invalid " + std::string(name));
    return x;
}
real relative(complex x, complex y) {
    const real magnitude = std::max(std::abs(x), std::abs(y));
    return magnitude == 0 ? 0 : std::abs(x - y) / magnitude;
}
} // namespace

int main(int argc, char **argv) try {
    if (argc < 8) {
        std::cerr << "Usage: hepcat-sm-six-transverse CHECKOUT POINTS [--first-seed SEED] LEG1 ... LEGN\n";
        return 1;
    }
    const std::filesystem::path root = argv[1];
    const auto count = integer("point count", argv[2]);
    std::uint64_t first_seed = 2227;
    int first_leg = 3;
    if (std::string_view(argv[3]) == "--first-seed") {
        first_seed = integer("first seed", argv[4]);
        first_leg = 5;
    }
    if (!count || count - 1 > std::numeric_limits<std::uint64_t>::max() - first_seed || argc - first_leg < 5)
        throw std::invalid_argument("Expected a nonempty seed range and at least five legs");
    const std::vector<std::string> legs(argv + first_leg, argv + argc);
    const model vertices(root / "models", 1, "SM"), lower(root / "models", 2, "SM", legs.size() - 1);
    amplitude process(legs, vertices, lower);
    const ordered_shift_evaluator prediction(process, {}, 2);
    const auto values = model_parameters(vertices);
    Algebra algebra;
    std::vector<Id> mass_symbols;
    std::vector<real> masses;
    for (const auto &name : process.external_masses()) {
        const auto mass = algebra.parse(name);
        mass_symbols.push_back(mass);
        masses.push_back(evaluate_scalar(algebra, mass, values).real());
    }
    algebra.setKinematics(mass_symbols, {});
    std::cout << "Signed channels " << prediction.channels() << '\n';
    // Compile all constructive evaluators before loading the independent reference.
    const precise_ordered_shift_evaluator precise_prediction(process, {}, 2);
    std::cout << "Inclusive phase-space seeds " << first_seed << " to " << first_seed + count - 1
              << std::endl;
    constexpr real tolerance = 1e-6L;
    std::vector<complex> frozen;
    real worst_shift = 0;
    std::size_t shift_replays = 0;
    const auto start = std::chrono::steady_clock::now();
    for (std::size_t i = 0; i < count; ++i) {
        const auto seed = first_seed + i;
        auto p = sample_point(masses, seed);
        complex x, y;
        real error = std::numeric_limits<real>::infinity();
        try {
            x = prediction(p, 581);
            p.change_references(seed + 1981);
            y = prediction(p, 877);
            error = relative(x, y);
        } catch (const residue_singular &) {
        }
        if (!std::isfinite(error) || error > tolerance) {
            ++shift_replays;
            const auto original = sample_point(masses, seed);
            auto wide = precision::reconstruct(original, precise_prediction.masses());
            x = precise_prediction(wide, 581).narrow();
            wide.reference_seed = seed + 1981;
            y = precise_prediction(wide, 877).narrow();
            const auto replay = relative(x, y);
            std::cout << "Shift precision replay, seed " << seed << ", raw " << error << ", replay " << replay
                      << '\n';
            error = replay;
            if (!std::isfinite(error) || error > tolerance) {
                std::cerr << "FAIL shift/reference independence, seed " << seed << ", relative " << error
                          << '\n';
                return 2;
            }
        }
        worst_shift = std::max(worst_shift, error);
        frozen.push_back(x);
    }
    const auto seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    std::cout << "Frozen " << count << " predictions, max shift/reference residual " << worst_shift
              << ", shift replays " << shift_replays << ", seconds per evaluation " << seconds / (2 * count)
              << std::endl;

    const model rules(root / "tests" / "reference-models" / "calchep", 1, "SM");
    amplitude independent(legs, vertices, lower);
    independent.set_feynman_model(rules);
    independent.generate_feynman_diagrams(2);
    std::vector<Id> diagrams;
    for (const auto &row : independent.feynman_diagrams())
        diagrams.push_back(algebra.factorSum(
            feynman_to_spinors(algebra, validation_detail::import_expression(algebra, row.expression))));
    const auto parameters = model_parameters(rules);
    const auto precise_parameters = precise_model_parameters(rules);
    std::vector<int> reps;
    for (auto &leg : legs) {
        const auto &v = vertices.particle(leg);
        reps.push_back(v.color == 3 && leg == v.antiname ? -3 : v.color);
    }
    const expression_evaluator reference(algebra, algebra.add(diagrams), parameters, reps,
                                         &precise_parameters);
    std::size_t replays = 0, nonzero = 0;
    real worst_native = 0, worst_final = 0;
    for (std::size_t i = 0; i < count; ++i) {
        const auto seed = first_seed + i;
        const auto p = sample_point(masses, seed);
        auto expected = reference(p);
        auto actual = frozen[i];
        const auto raw_error = relative(expected, actual);
        worst_native = std::max(worst_native, raw_error);
        auto error = raw_error;
        if (error > tolerance || !std::isfinite(error)) {
            ++replays;
            const auto phase = precision::reconstruct(p, precise_prediction.masses());
            expected = reference.precise(p, phase).narrow();
            actual = precise_prediction(phase, 581).narrow();
            error = relative(expected, actual);
            std::cout << "Signed precision replay, seed " << seed << ", raw " << raw_error << ", replay "
                      << error << '\n';
        }
        if (!std::isfinite(error) || error > tolerance) {
            std::cerr << "FAIL signed amplitude, seed " << seed << ", prediction " << actual
                      << ", independent " << expected << ", relative " << error << '\n';
            return 2;
        }
        if (std::abs(expected) > 0)
            ++nonzero;
        worst_final = std::max(worst_final, error);
    }
    std::cout << "PASS signed " << count << ", nonzero " << nonzero << ", maximum raw " << worst_native
              << ", precision replays " << replays << ", maximum after replay " << worst_final << std::endl;
    return 0;
} catch (const std::exception &error) {
    std::cerr << error.what() << '\n';
    return 1;
}
