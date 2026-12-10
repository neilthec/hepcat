#include "hepcat.hpp"
#include "ordered_shift.hpp"
#include "validation_inventory.hpp"
#include "validation_precision_parameters.hpp"
#include <iostream>

using namespace hepcat;
using namespace hepcat::validation;
namespace hp = hepcat::validation::precision;

int main(int argc, char **argv) try {
    if (argc < 2)
        throw std::invalid_argument("Pass the model directory");
    model vertices(argv[1], 1, "SM"), lower(argv[1], 2, "SM");
    const std::vector<std::string> legs{"W+", "W-", "Z", "h", "h"};
    amplitude process(legs, vertices, lower);
    precise_ordered_shift_evaluator shifted(process, {}, 2);
    ordered_shift_evaluator native(process, {}, 2);
    std::vector<real> masses;
    Algebra algebra;
    std::vector<Id> mass_symbols;
    for (const auto &m : process.external_masses())
        mass_symbols.push_back(algebra.parse(m));
    for (const auto &m : shifted.masses())
        masses.push_back(hp::narrow_real(m));
    algebra.setKinematics(mass_symbols, {});
    const auto precise_values = precise_model_parameters(lower);
    expression_evaluator reference(
        algebra, validation_detail::import_expression(algebra, lower.retrieve_amplitude(legs)),
        model_parameters(lower), {}, &precise_values);
    for (unsigned seed = 2229; seed < 2232; ++seed) {
        const auto sample = sample_point(masses, seed);
        const auto control = reference(sample);
        if (std::abs(native(sample, 581) - control) > 1e-8L * std::abs(control))
            throw std::logic_error("Signed native interpolation mismatch");
        auto p = hp::reconstruct(sample, shifted.masses());
        std::vector<hp::vector> states;
        for (std::size_t i = 0; i < legs.size(); ++i) {
            hp::vector s{hp::number(complex{0.75L, 0.125L}),
                         hp::number(complex{static_cast<real>(i + 1) / 8, 0.5L})};
            states.push_back(s);
            for (int j = 0; j < 2; ++j) {
                p.angles[i][j] = s[0] * p.angle_basis[i][0][j] + s[1] * p.angle_basis[i][1][j];
                p.squares[i][j] = s[0] * p.square_basis[i][0][j] + s[1] * p.square_basis[i][1][j];
            }
        }
        auto expected = reference.precise(sample, p);
        if (expected.magnitude() == 0)
            throw std::logic_error("empty signed five-point control");
        for (auto direction : {581, 877}) {
            auto result = shifted(p, states, direction);
            hp::scalar relative((result - expected).magnitude() / expected.magnitude(), hp::bits);
            std::cout << seed << ' ' << direction << " relative " << relative << '\n';
            if (relative > hp::wide_real(1e-30L))
                throw std::logic_error("Signed precision-replay mismatch");
        }
    }
    return 0;
} catch (const std::exception &e) {
    std::cerr << e.what() << '\n';
    return 1;
}
