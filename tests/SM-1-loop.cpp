// From the repository root
// cmake -S csource -B tests/results/higgs -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=ON
// cmake --build tests/results/higgs --target hepcat-sm-loop test_higgs_two_photons -j2
// tests/results/higgs/hepcat-sm-loop models
// ctest --test-dir tests/results/higgs -R '^higgs_two_photons$' --output-on-failure
//
// Change the three masses below together for a different benchmark.
// Only the top and W contributions are included. Internal widths vanish.
#include "higgs_top.hpp"
#include "higgs_vector.hpp"
#include "model.hpp"

#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>

int main(int argc, char** argv) {
    try {
        if (argc != 2) throw std::invalid_argument("Usage: hepcat-sm-loop models");
        const hepcat::model sm(argv[1], 1, "SM");
        const long double mh = 125, mt = 173, mw = 80.4L;
        const unsigned order = 64;
        const auto top = hepcat::sm_loop::higgs_top(sm, mh, mt, order);
        const auto w = hepcat::sm_loop::higgs_vector(sm, mh, mw, order);
        const auto total = top.weighted + w.weighted;
        std::cout << std::setprecision(13)
                  << "h -> gamma gamma, top and W loops only\n"
                  << "Masses in GeV   h " << mh << "   top " << mt << "   W " << mw
                  << "\n\nForm factors (real, imaginary), common alpha/(2 pi v) stripped\n"
                  << "  Top, unit charge and color   " << top.form_factor
                  << "\n  Top, including color and charge " << top.weighted
                  << "\n  W                              " << w.weighted
                  << "\n  Coherent sum                   " << total
                  << "\n  Squared magnitude             " << std::norm(total)
                  << "\n\nW numerator after spin sums and cancellation of UV poles\n"
                  << "  Coefficient of J0             " << w.scalar_coefficient
                  << "\n  Coefficient of Jxy            " << w.moment_coefficient
                  << "\n  Large-invariant limit         " << w.large_s_limit << '\n';
    } catch (const std::exception& e) {
        std::cerr << "Higgs example failed. " << e.what() << '\n';
        return 1;
    }
}
