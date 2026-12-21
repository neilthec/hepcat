// Embed a single quark vacuum polarization in the gluon exchanged
// between two distinct quark flavors. Run with the models directory
// and the MadLoop vacuum.csv fixture as the two arguments.
#include "model.hpp"
#include "sm_vacuum.hpp"
#include "validation_numeric.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <tuple>

namespace {
using real = long double;
using complex = std::complex<real>;
using point = std::tuple<std::string, std::string, real, real>;

void require(bool ok, const std::string& message) {
    if (!ok) throw std::runtime_error(message);
}

void run(const std::string& models, const std::string& path) {
    const hepcat::model sm(models, 1, "SM", 3);
    const auto p = hepcat::validation::model_parameters(sm);
    auto value = [&](const std::string& key) {
        if (auto it = p.find(key); it != p.end()) return it->second.real();
        for (const auto& item : sm.variables())
            if (item.name == key) return p.at(sm.algebra().format(item.symbol)).real();
        throw std::runtime_error("Missing model parameter "+key);
    };
    auto mass = [&](const std::string& name) { return value(sm.particle(name).mass); };
    const real pi = std::acos(-1.L), e = value("EE"), g = value("GG");
    const real mw = value("MW"), sw = value("SW"), mz = mw / std::sqrt(1-sw*sw);
    const hepcat::sm_loop::vacuum_parameters input{mz, e*e/(4*pi), g*g/(4*pi), mz, mw};
    const real u = mass("u"), d = mass("d");

    std::set<point> needed;
    for (const auto energy : {2.L, 25.L, 300.L, 500.L}) {
        for (const auto cosine : {-.64L, .30L}) {
            for (const auto flavor : {"u","d","s","c","b","t"}) {
                needed.emplace("annihilation", flavor, energy, cosine);
                needed.emplace("scattering", flavor, energy, cosine);
            }
            needed.emplace("top", "t", energy, cosine);
        }
    }

    std::ifstream file(path);
    require(bool(file), "Cannot open "+path);
    std::string line;
    std::getline(file, line);
    if (!line.empty() && line.back() == '\r') line.pop_back();
    require(line == "channel,slot,flavor,mass,energy,cosine,q2,mu,alpha_s,born,"
                    "double_pole,single_pole,finite,imaginary,imag_single_pole",
            "Unexpected vacuum table header");
    unsigned count = 0;
    real max_pole = 0, max_finite = 0;
    while (std::getline(file, line)) {
        ++count;
        std::replace(line.begin(), line.end(), ',', ' ');
        std::istringstream in(line);
        std::string channel, slot, flavor, extra;
        real m, E, c, q2, mu, alpha_s, B, D, P, F, I, J;
        require(bool(in >> channel >> slot >> flavor >> m >> E >> c >> q2 >> mu >> alpha_s
                        >> B >> D >> P >> F >> I >> J) && !(in >> extra),
                "Malformed vacuum row "+std::to_string(count));
        require(needed.erase({channel, flavor, E, c}) == 1, "Unexpected or repeated point "+line);
        require(slot == (channel == "top" ? "t" : "b"), "Unexpected quark test slot");
        const real s = E*E;
        const real transfer = channel == "scattering"
            ? -(s-(u+d)*(u+d))*(s-(u-d)*(u-d))*(1-c)/(2*s) : s;
        auto near = [](real x, real y) { return std::abs(x-y) <= 2.e-13L*std::abs(y); };
        require(near(m, mass(flavor)) && near(q2, transfer) && near(mu, input.scale)
                && near(alpha_s, input.alpha_s) && B > 0 && std::isfinite(B),
                "Kinematics or model mismatch at "+line);

        // The insertion multiplies the tree by -Pi, independently of its
        // spin and color. The table stores 2 B* V, including all couplings.
        const auto gluon = hepcat::sm_loop::fermion_vacuum(sm, flavor, mass(flavor),
                                                          transfer, input).gluon;
        const real pole = std::max(std::abs(D/B), std::abs(complex(P,J)/B+2.L*gluon.pole));
        const real finite = std::abs(complex(F,I)/B+2.L*gluon.finite);
        require(pole < 1.e-11L && finite < 1.e-11L, "Vacuum insertion mismatch at "+line);
        max_pole = std::max(max_pole, pole);
        max_finite = std::max(max_finite, finite);
    }
    require(needed.empty(), "Missing vacuum insertion points");
    std::cout << count << " massive quark insertions, six flavors, both signs of q^2\n"
              << std::scientific << std::setprecision(5)
              << "  Largest pole residual / Born square    " << max_pole << '\n'
              << "  Largest finite residual / Born square  " << max_finite << '\n';
}
} // namespace

int main(int argc, char** argv) {
    try {
        require(argc == 3, "Usage: test_sm_gluon_quark_vacuum models vacuum.csv");
        run(argv[1], argv[2]);
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
