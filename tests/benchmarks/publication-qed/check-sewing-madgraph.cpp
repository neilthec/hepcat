// Check the native QED sewing generator against the fixed-helicity MadGraph
// bridges produced by HEPCAT for electron-positron annihilation in QED.
// Build and run instructions are in tests/QED-10-point/README.md.
#include "qed_sewing.hpp"
#include <dlfcn.h>
#include <algorithm>
#include <cctype>
#include <fstream>
#include <sstream>
#include <filesystem>
#include <iomanip>
#include <iostream>

namespace {
template <typename Function>
Function symbol(void* library, const char* name) {
    if (auto* fn = dlsym(library, name)) return reinterpret_cast<Function>(fn);
    throw std::runtime_error(std::string("Missing MadGraph entry point ") + name);
}

// Read the same external ordering used to build the reference library. Cross
// the outgoing charges before passing the list to the all-incoming generator.
std::vector<std::string> incoming_legs(const std::filesystem::path& project) {
    std::ifstream file(project / "generate.mg5");
    for (std::string line; std::getline(file, line);) {
        std::istringstream input(line);
        std::string command, beam1, beam2, arrow, leg;
        if (!(input >> command) || command != "generate") continue;
        if (!(input >> beam1 >> beam2 >> arrow) || beam1 != "e-" || beam2 != "e+" || arrow != ">")
            throw std::runtime_error("Expected an electron and a positron in the initial state");
        std::vector<std::string> result{"e","E"};
        while (input >> leg) {
            if (leg == "/" || leg.find('=') != std::string::npos) break;
            if (leg == "a") result.push_back("A.+");
            else if (leg == "e+") result.push_back("e");
            else if (leg == "e-") result.push_back("E");
            else throw std::runtime_error("Unexpected QED final-state particle " + leg);
        }
        if (result.size() < 4 || result.size() > 10)
            throw std::runtime_error("This validation sweep supports four through ten legs");
        return result;
    }
    throw std::runtime_error("Missing process in " + (project / "generate.mg5").string());
}

struct qed_inputs { long double mass = 0, inverse_alpha = 0; };

qed_inputs read_inputs(const std::string& card) {
    std::ifstream file(card);
    qed_inputs result;
    std::string block;
    for (std::string line; std::getline(file, line);) {
        line = line.substr(0, line.find('#'));
        for (auto& c : line) c = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
        std::istringstream input(line);
        std::string key, text;
        if (!(input >> key)) continue;
        if (key == "BLOCK") { input >> block; continue; }
        if (key == "DECAY") {
            block.clear();
            int pdg;
            if (input >> pdg >> text && (std::abs(pdg) == 11 || pdg == 22)) {
                std::replace(text.begin(), text.end(), 'D', 'E');
                if (std::stold(text) != 0) throw std::runtime_error("Set the electron and photon widths to zero");
            }
            continue;
        }
        if (!((block == "MASS" && key == "11") || (block == "SMINPUTS" && key == "1"))) continue;
        if (!(input >> text)) throw std::runtime_error("Missing parameter in " + card);
        std::replace(text.begin(), text.end(), 'D', 'E');
        (block == "MASS" ? result.mass : result.inverse_alpha) = std::stold(text);
    }
    if (!(result.mass > 0 && result.inverse_alpha > 0) ||
        !std::isfinite(result.mass) || !std::isfinite(result.inverse_alpha))
        throw std::runtime_error("Expected a positive electron mass and inverse electromagnetic coupling in " + card);
    return result;
}
}

int main(int argc, char** argv) try {
    using namespace hepcat;
    using namespace hepcat::validation;
    namespace fs = std::filesystem;
    if (argc != 5) throw std::invalid_argument("Use REPO_ROOT MADGRAPH_LIBRARY POINTS FIRST_SEED");
    const int samples = std::stoi(argv[3]);
    if (samples <= 0) throw std::invalid_argument("Supply a positive sample count");
    const auto first = std::stoull(argv[4]);
    const auto path = fs::absolute(argv[2]);
    const auto card = (path.parent_path()/"process/Cards/param_card.dat").string();
    if (!fs::is_regular_file(card)) throw std::runtime_error("Missing MadGraph parameter card " + card);
    auto process = incoming_legs(path.parent_path());
    const auto inputs = read_inputs(card);
    void* library = dlopen(path.c_str(), RTLD_NOW | RTLD_LOCAL);
    if (!library) throw std::runtime_error(dlerror());
    int quiet = 0;
    symbol<void(*)(int*)>(library, "setparamlog_")(&quiet);
    symbol<void(*)(const char*,size_t)>(library, "setpara_")(card.c_str(), card.size());
    auto mg = symbol<void(*)(double*,int*,double*)>(library, "hepcat_mg_evaluate");

    const auto legs = process.size();
    model blocks(fs::path(argv[1])/"tests/reference-models/qed-sewing", 3);
    const auto charge = std::sqrt(4 * std::acos(-1.L) / inputs.inverse_alpha);
    const auto parameters = model_parameters(blocks, {{"Me", inputs.mass}, {"EE", charge}});
    std::vector<real> masses(legs, 0);
    std::vector<std::size_t> photons, charged;
    for (std::size_t i = 0; i < legs; ++i) {
        if (process[i] == "A.+") photons.push_back(i);
        else { charged.push_back(i); masses[i] = inputs.mass; }
    }
    std::cout << "negative_photons seed physical_relative_error spurious_relative_error\n" << std::setprecision(12);
    for (std::size_t negative = 0; negative <= photons.size(); ++negative) {
        if (negative) process[photons[photons.size()-negative]] = "A.-";
        auto physical = generate_qed_amitude(process, blocks, generation_references::physical).evaluator(parameters);
        auto spurious = generate_qed_amitude(process, blocks, generation_references::cyclic).evaluator(parameters);
        for (int sample = 0; sample < samples; ++sample) {
            auto p = sample_point(masses, first+sample);
            std::vector<int> helicities(legs);
            std::vector<double> momenta(4*legs);
            for (std::size_t i = 0; i < legs; ++i) {
                for (int j = 0; j < 4; ++j) momenta[4*i+j] = (i < 2 ? 1 : -1)*p.momenta[i][j];
                if (masses[i] == 0) helicities[i] = process[i] == "A.+" ? -1 : 1;
            }
            real from_mg = 0, from_physical = 0, from_spurious = 0;
            // Compare each photon assignment after summing every massive spin
            // independently. The two programs may choose different spin bases.
            for (unsigned spin = 0; spin < (1u << charged.size()); ++spin) {
                for (std::size_t j = 0; j < charged.size(); ++j) {
                    const auto i = charged[j];
                    const int column = (spin >> j) & 1;
                    p.angles[i] = p.angle_basis[i][column];
                    p.squares[i] = p.square_basis[i][column];
                    helicities[i] = column ? 1 : -1;
                }
                double reference = 0;
                mg(momenta.data(), helicities.data(), &reference);
                from_mg += reference;
                from_physical += std::norm(physical(p));
                from_spurious += std::norm(spurious(p));
            }
            if (!(from_mg > 0) || !std::isfinite(from_mg)) throw std::runtime_error("Invalid MadGraph spin sum");
            const real e1 = std::abs(from_physical-from_mg)/from_mg;
            const real e2 = std::abs(from_spurious-from_mg)/from_mg;
            std::cout << negative << ' ' << first+sample << ' ' << e1 << ' ' << e2 << std::endl;
            if (!(e1 <= 1e-6L && e2 <= 1e-6L)) throw std::runtime_error("MadGraph comparison failed");
        }
    }
    dlclose(library);
    return 0;
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
