#include "model.hpp"
#include "validation_dirac_current.hpp"
#include "validation_numeric.hpp"
#include <chrono>
#include <cmath>
#include <filesystem>
#include <iomanip>
#include <iostream>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <vector>

using namespace hepcat;
using namespace hepcat::validation;
using clk = std::chrono::steady_clock;

int main(int argc, char **argv) try {
    if (argc != 9)
        throw std::invalid_argument("Expected MODEL_DIR LEGS PAIRS MODEL START_NEG END_NEG FIRST_SEED COUNT");
    const int n = std::stoi(argv[2]), k = std::stoi(argv[3]), num = std::stoi(argv[4]);
    const int photons = n - 2 * k, startneg = std::stoi(argv[5]), endneg = std::stoi(argv[6]);
    const auto first = std::stoull(argv[7]), count = std::stoull(argv[8]);
    if (!count || n < 4 || n > 9 || k < 1 || k * 2 > n || (num != 4 && num != 5) || startneg < 0 ||
        startneg > endneg || endneg > photons)
        throw std::invalid_argument("invalid sample");
    const real charge = 1.L / 3;
    model catalog(argv[1], num, "publication");
    auto params = model_parameters(catalog, {{"Me", 1}, {"EE", charge}});
    std::vector<real> masses(n, 0);
    std::fill_n(masses.begin(), 2 * k, 1);
    for (int h = startneg; h <= endneg; ++h) {
        std::vector<int> roles;
        for (int i = 0; i < k; ++i) {
            roles.push_back(1);
            roles.push_back(-1);
        }
        if (k == 2)
            std::swap(roles[2], roles[3]);
        roles.insert(roles.end(), photons - h, 2);
        roles.insert(roles.end(), h, -2);
        std::vector<std::string> legs;
        for (int r : roles)
            legs.emplace_back(r == 1 ? "e" : r == -1 ? "E" : r == 2 ? "A.+" : "A.-");
        const auto setup = clk::now();
        Algebra arena;
        auto root = validation_detail::import_expression(arena, catalog.retrieve_amplitude(legs));
        expression_evaluator eval(arena, root, params);
        dirac_current::recursion independent(roles);
        const auto start = clk::now();
        unsigned flags = 0;
        real worst = -1;
        std::uint64_t worst_seed = 0;
        complex worst_model, worst_feynman;
        for (std::uint64_t j = 0; j < count; ++j) {
            auto seed = first + j;
            auto p = sample_point(masses, seed);
            auto x = eval(p), y = independent(p, charge, dirac_current::gauge::independent);
            auto scale = std::max(std::abs(x), std::abs(y));
            auto d = scale > 0 && std::isfinite(std::abs(x)) && std::isfinite(std::abs(y))
                         ? std::abs(x - y) / scale
                         : std::numeric_limits<real>::infinity();
            if (d > worst) {
                worst = d;
                worst_seed = seed;
                worst_model = x;
                worst_feynman = y;
            }
            if (!(d <= 1e-7)) {
                ++flags;
                std::cerr << std::setprecision(17) << "FLAG " << n << ' ' << k << ' ' << h << ' ' << num
                          << ' ' << seed << ' ' << d << ' ' << x << ' ' << y << std::endl;
            }
        }
        auto elapsed = std::chrono::duration<double>(clk::now() - start).count();
        auto init = std::chrono::duration<double>(start - setup).count();
        std::cout << std::setprecision(17) << n << '\t' << k << '\t' << h << '\t' << num << '\t' << first
                  << '\t' << count << '\t' << worst << '\t' << worst_seed << '\t' << flags << '\t'
                  << worst_model.real() << '\t' << worst_model.imag() << '\t' << worst_feynman.real() << '\t'
                  << worst_feynman.imag() << '\t' << init << '\t' << elapsed << std::endl;
    }
    return 0;
} catch (std::exception const &e) {
    std::cerr << e.what() << std::endl;
    return 2;
}
