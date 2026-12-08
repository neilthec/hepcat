// Compare the stored equal-helicity rows against MadGraph and the Abelian
// permutation sum of Eq. (35) of Ochirov, arXiv:1802.06730.
#include "../evaluate.hpp"
#include "ochirov35.hpp"
#include <chrono>
#include <dlfcn.h>
#include <filesystem>
#include <iomanip>
#include <iostream>
#include <stdexcept>

using namespace qed_rate;
namespace fs = std::filesystem;

class shared_library {
    void* handle_;
public:
    explicit shared_library(const fs::path& path) : handle_(dlopen(path.c_str(), RTLD_LOCAL | RTLD_NOW)) {
        if (!handle_) throw std::runtime_error(dlerror());
    }
    shared_library(const shared_library&) = delete;
    shared_library& operator=(const shared_library&) = delete;
    ~shared_library() { dlclose(handle_); }

    template<typename T> T symbol(const char* name) const {
        void* address = dlsym(handle_, name);
        if (!address) throw std::runtime_error(std::string("Missing library symbol: ") + name);
        return reinterpret_cast<T>(address);
    }
};

struct comparison {
    real worst = 0;
    std::uint64_t worst_seed = 0;
    unsigned flagged = 0;
    void add(real absolute_error, real scale, std::uint64_t seed) {
        if (!(scale > 0) || !std::isfinite(scale) || !std::isfinite(absolute_error))
            throw std::runtime_error("Nonfinite or vanishing comparison scale at seed " + std::to_string(seed));
        real error = absolute_error / scale;
        if (error > worst) {
            worst = error;
            worst_seed = seed;
        }
        if (error > 1e-7) ++flagged;
    }
};

fs::path model_module(const fs::path& directory, int legs, int model) {
#ifdef __APPLE__
    const char* suffix = ".dylib";
#else
    const char* suffix = ".so";
#endif
    return directory / (std::to_string(legs) + "-1-" + std::to_string(model) + suffix);
}

template<int N>
bool compare(const fs::path& directory, const fs::path& reference_library,
             const fs::path& card, std::uint64_t first, int count) {
    constexpr int legs = N + 2;
    shared_library lib4(model_module(directory, legs, 4)), lib5(model_module(directory, legs, 5));
    family physical(legs, 1, lib4.symbol<const int*>("model_words"), lib4.symbol<const real*>("model_constants"));
    family spurious(legs, 1, lib5.symbol<const int*>("model_words"), lib5.symbol<const real*>("model_constants"));

    shared_library mg(reference_library);
    int quiet = 0;
    mg.symbol<void (*)(int*)>("setparamlog_")(&quiet);
    std::string path = card.string();
    if (!fs::is_regular_file(card)) throw std::runtime_error("Missing MadGraph parameter card: " + path);
    mg.symbol<void (*)(const char*, size_t)>("setpara_")(path.data(), path.size());
    auto madgraph = mg.symbol<void (*)(double*, int*, double*)>("hepcat_mg_evaluate");

    comparison signed_errors[2], rate_errors[2];
    std::vector<real> masses(legs);
    masses[0] = masses[1] = 1;
    mapping identity;
    std::iota(identity.begin(), identity.end(), 0);
    for (int j = 0; j < count; ++j) {
        auto seed = first + j;
        auto p = hepcat::validation::sample_point(masses, seed);
        typename hepcat_literature_all_positive::Ochirov35<N>::Momenta physical_momenta;
        std::array<double,4*legs> mg_momenta;
        for (int i = 0; i < legs; ++i) {
            for (int k = 0; k < 4; ++k) {
                real x = i < 2 ? p.momenta[i][k] : -p.momenta[i][k];
                physical_momenta[i][k] = x;
                mg_momenta[4*i+k] = x;
            }
        }
        geometry kinematics(p, 2);
        std::array<complex,4> model_values[2];
        physical.rows.at(0).amplitudes(kinematics, identity, model_values[0].data(), false);
        spurious.rows.at(0).amplitudes(kinematics, identity, model_values[1].data(), false);
        if constexpr (N <= 6) {
            hepcat_literature_all_positive::Ochirov35<N> reference(physical_momenta, 1, real(1)/3);
            for (int form = 0; form < 2; ++form) {
                real scale = 0, error = 0;
                for (int spin = 0; spin < 4; ++spin) {
                    auto known = reference.amplitude(2*(spin&1)-1, 2*(spin>>1)-1);
                    auto found = model_values[form][spin];
                    scale = std::max({scale, std::abs(found), std::abs(known)});
                    error = std::max(error, std::abs(known-found));
                }
                signed_errors[form].add(error, scale, seed);
            }
        }
        real reference_rate = 0;
        std::array<int,legs> helicities;
        helicities.fill(-1); // All-incoming positive helicity crosses to outgoing negative.
        for (int a : {-1,1}) {
            for (int b : {-1,1}) {
                helicities[0] = a;
                helicities[1] = b;
                double piece;
                madgraph(mg_momenta.data(), helicities.data(), &piece);
                if (!std::isfinite(piece) || piece < 0)
                    throw std::runtime_error("Invalid MadGraph rate at seed " + std::to_string(seed));
                reference_rate += piece;
            }
        }
        for (int form=0; form<2; ++form) {
            real rate = 0;
            for (auto value : model_values[form]) rate += std::norm(value);
            rate_errors[form].add(std::abs(rate-reference_rate), std::max(rate,reference_rate), seed);
        }
    }
    std::cout << "photons\tmodel\tpoints\tfirst_seed\tsigned_max\tsigned_worst_seed\tsigned_flags"
                 "\trate_max\trate_worst_seed\trate_flags\n";
    for (int form = 0; form < 2; ++form) {
        auto &s = signed_errors[form], &r = rate_errors[form];
        std::cout << std::setprecision(18) << N << '\t' << 4+form << '\t' << count << '\t' << first << '\t';
        if constexpr (N <= 6) std::cout << s.worst << '\t' << s.worst_seed << '\t' << s.flagged;
        else std::cout << "NA\tNA\tNA";
        std::cout << '\t' << r.worst << '\t' << r.worst_seed << '\t' << r.flagged << '\n';
    }
    return !(signed_errors[0].flagged || signed_errors[1].flagged || rate_errors[0].flagged || rate_errors[1].flagged);
}

int main(int argc, char** argv) try {
    if (argc != 7) throw std::invalid_argument("Use PHOTONS COUNT OFFSET MODULE_DIRECTORY MADGRAPH_LIBRARY PARAM_CARD");
    int n = std::stoi(argv[1]), count = std::stoi(argv[2]), offset = std::stoi(argv[3]);
    if (count < 1 || offset < 0 || n < 2 || n > 7) throw std::invalid_argument("Expected positive count, nonnegative offset and 2 to 7 photons");
    std::uint64_t first = 202612080000ULL + 1000000ULL*n + offset;
    auto run = [&](auto photons) { return compare<decltype(photons)::value>(argv[4],argv[5],argv[6],first,count); };
    bool passed;
    switch (n) {
        case 2: passed = run(std::integral_constant<int,2>{}); break;
        case 3: passed = run(std::integral_constant<int,3>{}); break;
        case 4: passed = run(std::integral_constant<int,4>{}); break;
        case 5: passed = run(std::integral_constant<int,5>{}); break;
        case 6: passed = run(std::integral_constant<int,6>{}); break;
        case 7: passed = run(std::integral_constant<int,7>{}); break;
        default: return 2;
    }
    return passed ? 0 : 1;
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 2;
}
