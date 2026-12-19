// Compare HEPCAT's tensor-integral evaluation with standalone MadLoop.
// This executable only consumes MadLoop data to check the answers.
#include "qed_nlo_matrix.hpp"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <utility>

using hepcat::qed_nlo::event;
using hepcat::qed_nlo::matrix;

namespace {
event centre_of_mass(const std::string& legs, double z, double energy = 2.5) {
    event p{};
    for (int i : {0,2}) {
        const double m1 = (legs.at(i) != 'a'), m2 = (legs.at(i+1) != 'a');
        const double e = (energy*energy + m1*m1 - m2*m2)/(2*energy);
        const double k = std::sqrt(e*e - m1*m1);
        const double c = i ? z : 1., x = k*std::sqrt(1-c*c);
        p[i]   = {e, x, 0, k*c};
        p[i+1] = {energy-e, -x, 0, -k*c};
    }
    return p;
}

double error(double a, double b) {
    if (!std::isfinite(a) || !std::isfinite(b) || b == 0.)
        throw std::runtime_error("Invalid nonzero comparison");
    return std::abs((a-b)/b);
}

void compare(const matrix& evaluate, const std::string& name, const std::string& legs,
             int nodes) {
    std::ifstream file(name+".tsv");
    std::string header;
    if (!std::getline(file,header) || header != "cosine\tweight\tborn\tfinite\tpole\tdouble")
        throw std::runtime_error("Missing or invalid MadLoop file "+name+".tsv");
    const double acceptance = (name == "ep" || name == "ee") ? .8 : 1.;
    double max_b = 0, max_v = 0, max_p = 0, max_d = 0, interval = 0;
    double previous = -acceptance;
    for (int i = 0; i < nodes; ++i) {
        double z, w, b, v, ir, ir2;
        if (!(file >> z >> w >> b >> v >> ir >> ir2)
            || !(previous < z && z < acceptance && w > 0. && b > 0. && std::isfinite(ir2)))
            throw std::runtime_error("Invalid node "+name+" "+std::to_string(i));
        previous = z;
        interval += w;
        const auto p = centre_of_mass(legs,z);
        const auto a = evaluate.evaluate(legs,p);
        const double db = std::max(error(a.born,b),error(evaluate.born(legs,p),b));
        const double dv = error(a.finite,v), dp = error(a.pole,ir);
        max_b = std::max(max_b,db);
        max_v = std::max(max_v,dv);
        max_p = std::max(max_p,dp);
        max_d = std::max(max_d,std::abs(ir2));
        if (db > 1e-10 || dv > 1e-7 || dp > 1e-7 || std::abs(ir2) > 1e-14) {
            std::cerr << "Disagreement " << legs << ' ' << z << " HEPCAT "
                      << a.born << ' ' << a.finite << ' ' << a.pole
                      << " MadLoop " << b << ' ' << v << ' ' << ir << ' ' << ir2 << '\n';
            throw std::runtime_error("MadLoop disagreement");
        }
    }
    std::string extra;
    if ((file >> extra) || std::abs(interval-2*acceptance) > 1e-12)
        throw std::runtime_error("Wrong number of nodes or acceptance for "+name);
    std::cout << legs << '\t' << nodes << '\t' << max_b << '\t' << max_v << '\t'
              << max_p << '\t' << max_d << '\n';
}

void light_by_light(const matrix& evaluate, const std::string& results, int nodes) {
    // Reuse only the full-range quadrature abscissae and weights.
    std::ifstream angular("ann.tsv"), survey(results);
    std::string text;
    std::getline(angular,text);
    double integral = 0.;
    for (int i = 0; i < nodes; ++i) {
        double z,w;
        if (!(angular >> z >> w)) throw std::runtime_error("Missing angular nodes");
        std::getline(angular,text);
        const auto p = centre_of_mass("aaaa",z,1.);
        const auto a = evaluate.evaluate("aaaa",p);
        integral += w*a.finite;
    }
    // 1/(32 pi s) for d sigma/d z, divided by 2! for identical photons.
    const double sigma = 389379660.*integral/(64*std::acos(-1.));
    double mg, uncertainty;
    if (!(survey >> mg >> uncertainty) || !(mg > 0 && uncertainty > 0 && sigma > 0))
        throw std::runtime_error("Missing or invalid light-by-light result");
    const double residual = (sigma-mg)/uncertainty;
    std::cout << "aaaa [pb] HEPCAT " << sigma << " MadEvent " << mg << " +/- "
              << uncertainty << " residual in survey errors " << residual << '\n';
    if (!std::isfinite(residual) || std::abs(residual) > 5)
        throw std::runtime_error("Disagreement in integrated light-by-light scattering");
}
} // namespace

int main(int argc, char** argv) try {
    if (argc < 2 || argc > 4) throw std::runtime_error("Usage: compare MODELS [NODES [light.dat]]");
    const matrix evaluate(argv[1]);
    const int nodes = argc >= 3 ? std::stoi(argv[2]) : 16;
    std::cout << std::scientific << std::setprecision(6)
              << "legs\tnodes\tmax_rel_born\tmax_rel_finite\tmax_rel_pole\tmax_abs_double\n";
    for (const auto& channel : {std::pair{"ann","eEaa"}, {"inv","aaeE"},
                                {"com","eaea"}, {"ee","eeee"}, {"ep","eEeE"}})
        compare(evaluate,channel.first,channel.second,nodes);
    if (argc == 4) light_by_light(evaluate,argv[3],nodes);
    return 0;
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
