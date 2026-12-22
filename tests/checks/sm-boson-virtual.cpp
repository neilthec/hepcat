// The generated headers are the same for every family in a sector.
// Start a fresh executable per process, as for a host survey. Each
// line of input selects the energy, angle and subtraction scale.
#include <string>
#include <iostream>
#include <iomanip>
#include <stdexcept>
#include <cmath>

std::string hc_key, hc_field;
#include "boson_virtual.hpp"
#include "massive_subtraction.hpp"

// Test the integrated soft pole independently of the time-consuming
// loop calculation. Use unit Born normalization. All other inputs
// come from the exported metadata and the requested kinematics.
int soft_poles() {
    using namespace hepcat::sm_loop;
    using namespace massive_ir;
    channel c{};
    long double z;
    int qcd;
    while (std::cin >> c.roots >> z >> c.scale >> c.alpha >> c.alpha_s >> c.cut >> qcd) {
        for (auto& m:c.masses) std::cin >> m;
        for (auto& q:c.charge) {
            std::cin >> q;
            q/=3;
        }
        if (!std::cin) throw std::invalid_argument("Invalid soft kinematics");
        const born_point point(c,z);
        host_virtual unit;
        unit.born=1;
        if (qcd) unit.color[5]=-4.L/3;
        const auto ew=emission(point,unit,false).sum;
        const auto strong=emission(point,unit,true).sum;
        if (!std::isfinite(ew.finite) || !std::isfinite(strong.finite))
            throw std::runtime_error("Nonfinite soft integral");
        std::cout<<std::setprecision(18)<<ew.pole<<' '<<strong.pole<<'\n';
    }
    return std::cin.eof()?0:1;
}

int main(int argc, char** argv) try {
    if (argc == 2 && std::string(argv[1])=="--poles") return soft_poles();
    if (argc != 4) throw std::invalid_argument("Supply models, incident code and outgoing field");
    const hepcat::model sm(argv[1], 1, "SM", 4);
    hc_key = argv[2];
    hc_field = argv[3];
    const auto scale = hepcat::sm_loop::model_ew_inputs(sm).scale;
    long double roots, z, mu;
    unsigned count = 0;
    while (std::cin >> roots >> z >> mu) {
        if (!(std::abs(mu-scale) < 1.e-10L)) throw std::invalid_argument("Scale mismatch");
        const auto v = hepcat::sm_loop::boson_virtual(sm, roots, z);
        std::cout << std::setprecision(18) << "Virtual " << v.born << ' '
                  << v.ew_single << ' ' << v.ew_finite << ' ' << v.ew_double << ' '
                  << v.qcd_single << ' ' << v.qcd_finite << ' ' << v.qcd_double;
        for (auto x : v.color) std::cout << ' ' << x;
        std::cout << std::endl;
        ++count;
    }
    if (!count || !std::cin.eof()) throw std::invalid_argument("Invalid kinematic grid");
} catch (const std::exception& x) {
    std::cerr << x.what() << std::endl;
    return 1;
}
