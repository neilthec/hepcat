#include "model.hpp"
#include "validation_dirac_current.hpp"
#include "validation_precision_parameters.hpp"
#include "wide-dirac.hpp"
#include <iomanip>
#include <iostream>
using namespace hepcat;
using namespace hepcat::validation;

int main(int argc, char **argv) try {
    if (argc < 7)
        throw std::invalid_argument("Use MODELS N K H MODEL SEED [SEED..]");
    mpf_set_default_prec(precision::bits);
    int n = std::stoi(argv[2]), k = std::stoi(argv[3]), h = std::stoi(argv[4]), m = std::stoi(argv[5]);
    model catalog(argv[1], m, "publication");
    std::vector<int> roles;
    for (int i = 0; i < k; ++i) {
        roles.push_back(1);
        roles.push_back(-1);
    }
    if (k == 2)
        std::swap(roles[2], roles[3]);
    roles.insert(roles.end(), n - 2 * k - h, 2);
    roles.insert(roles.end(), h, -2);
    std::vector<std::string> legs;
    for (auto r : roles)
        legs.emplace_back(r == 1 ? "e" : r == -1 ? "E" : r == 2 ? "A.+" : "A.-");
    std::vector<real> masses(n);
    std::fill_n(masses.begin(), 2 * k, 1);
    Algebra a;
    auto tree = validation_detail::import_expression(a, catalog.retrieve_amplitude(legs));
    auto pars = model_parameters(catalog, {{"Me", 1}, {"EE", 1.L / 3}});
    auto exact = precise_model_parameters(catalog, {{"Me", 1}, {"EE", 1.L / 3}});
    // Match charge as supplied (a binary number) on both the model and reference.
    auto charge = precision::wide_real(1.L / 3);
    expression_evaluator amp(a, tree, pars, {}, &exact);
    dirac_current::recursion native_ref(roles);
    wide_dirac::recursion precise_ref(roles);
    for (int j = 6; j < argc; ++j) {
        auto seed = std::stoull(argv[j]);
        auto p = sample_point(masses, seed);
        auto chart = precision::reconstruct(p);
        wide_dirac::point wide(chart);
        auto x = amp.precise(p, chart), y = precise_ref(wide, charge, wide_dirac::gauge::independent).v;
        auto model_native = amp(p), feyn_native = native_ref(p, 1.L / 3, dirac_current::gauge::independent);
        auto scale = std::max(x.magnitude(), y.magnitude());
        if (scale <= 0)
            throw std::runtime_error("zero amplitude scale");
        mpf_class d((x - y).magnitude() / scale, 160);
        auto relative = [](auto a, auto b) { return std::abs(a - b) / std::max(std::abs(a), std::abs(b)); };
        std::cout << std::setprecision(25) << n << '\t' << k << '\t' << h << '\t' << m << '\t' << seed << '\t'
                  << d << '\t' << x.x << '\t' << x.y << '\t' << y.x << '\t' << y.y << '\t'
                  << relative(model_native, feyn_native) << '\t' << relative(feyn_native, y.narrow())
                  << std::endl;
    }
} catch (std::exception const &e) {
    std::cerr << e.what() << '\n';
    return 2;
}
