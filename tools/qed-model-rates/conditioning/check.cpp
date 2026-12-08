#include "model.hpp"
#include "validation_dirac_current.hpp"
#include "validation_precision.hpp"
#include "validation_precision_parameters.hpp"

#include <iomanip>
#include <iostream>
#include <limits>
#include <memory>

using namespace hepcat;
using namespace hepcat::validation;
namespace hp = hepcat::validation::precision;

// A physical 2->3 event at sqrt(s)=10 with m=1. The first two photons have
// energy ratio 1:2 and opening angle 2 atan(t). Momentum conservation fixes
// the recoil photon and energy conservation fixes the overall scale.
hp::phase_point collinear_event(int exponent) {
    using hp::scalar;
    scalar t = 1;
    for (int j = 0; j < exponent; ++j)
        t /= 10;
    scalar cosine = (1 - t * t) / (1 + t * t);
    scalar sine = 2 * t / (1 + t * t);
    hp::four u{1, 1, 0, 0}, v{2, 2 * cosine, 6 * sine / 5, 8 * sine / 5};
    hp::four w{};
    for (int j = 1; j < 4; ++j)
        w[j] = -u[j] - v[j];
    w[0] = sqrt(w[1] * w[1] + w[2] * w[2] + w[3] * w[3]);
    scalar scale = 10 / (3 + w[0]);
    for (auto *p : {&u, &v, &w})
        for (auto &c : *p)
            c *= -scale;
    scalar beam = sqrt(scalar(24));
    return hp::from_momenta({{5, 0, 0, beam}, {5, 0, 0, -beam}, u, v, w}, {1, 1, 0, 0, 0}, 20261208,
                            2391, 0);
}

// Round each input spinor, scalar product and momentum separately so that both
// calculations refer to the same analytic on-shell point.
point rounded(const hp::phase_point &h) {
    point p;
    p.reference_seed = h.reference_seed;
    for (size_t i = 0; i < h.masses.size(); ++i) {
        p.masses.push_back(hp::narrow_real(h.masses[i]));
        four_vector v;
        spinor a, s;
        std::array<spinor, 2> ab, sb;
        for (int j = 0; j < 4; ++j)
            v[j] = hp::narrow_real(h.momenta[i][j]);
        for (int j = 0; j < 2; ++j) {
            a[j] = h.angles[i][j].narrow();
            s[j] = h.squares[i][j].narrow();
            for (int col = 0; col < 2; ++col) {
                ab[col][j] = h.angle_basis[i][col][j].narrow();
                sb[col][j] = h.square_basis[i][col][j].narrow();
            }
        }
        p.angle_basis.push_back(ab);
        p.square_basis.push_back(sb);
        p.momenta.push_back(v);
        p.angles.push_back(a);
        p.squares.push_back(s);
    }
    for (auto &x : h.scalar_products)
        p.scalar_products.push_back(hp::narrow_real(x));
    return p;
}
int main(int argc, char **argv) try {
    if (argc != 2)
        throw std::invalid_argument("Expected publication models directory");
    mpf_set_default_prec(256);
    std::vector<std::unique_ptr<expression_evaluator>> evaluators;
    std::vector<std::string> legs{"e", "E", "A.+", "A.+", "A.+"};
    for (int form : {4, 5}) {
        model catalog(argv[1], form);
        Algebra arena;
        auto root = validation_detail::import_expression(arena, catalog.retrieve_amplitude(legs));
        parameters overrides{{"Me", 1}, {"EE", 1.L / 3}};
        // Promote the same native charge used by the standard evaluator.
        auto exact = precise_model_parameters(catalog, overrides);
        evaluators.push_back(std::make_unique<expression_evaluator>(
            arena, root, model_parameters(catalog, overrides), std::vector<int>{}, &exact));
    }
    dirac_current::recursion feynman({1, -1, 2, 2, 2});
    std::cout << "precision " << std::numeric_limits<real>::digits << ' ' << hp::bits << '\n';
    std::cout << std::setprecision(70);
    for (int exponent = 1; exponent <= 10; ++exponent) {
        auto h = collinear_event(exponent);
        for (int spin = 0; spin < 4; ++spin) {
            for (int i = 0; i < 2; ++i) {
                h.angles[i] = h.angle_basis[i][(spin >> i) & 1];
                h.squares[i] = h.square_basis[i][(spin >> i) & 1];
            }
            point p = rounded(h);
            auto reference = feynman(p, 1.L / 3, dirac_current::gauge::independent);
            for (int j = 0; j < 2; ++j) {
                const auto &eval = *evaluators[j];
                auto lhs = eval(p);
                auto wide = eval.precise(p, h);
                std::cout << "A " << exponent << ' ' << spin << ' ' << 4 + j << ' ' << lhs.real()
                          << ' ' << lhs.imag() << ' ' << wide.x << ' ' << wide.y << ' '
                          << reference.real() << ' ' << reference.imag() << '\n';
            }
        }
        std::cout << "P " << exponent;
        for (const auto &v : h.momenta)
            for (const auto &x : v)
                std::cout << ' ' << hp::narrow_real(x);
        std::cout << '\n';
    }
    return 0;
} catch (const std::exception &e) {
    std::cerr << e.what() << '\n';
    return 1;
}
