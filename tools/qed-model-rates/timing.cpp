#include "evaluate.hpp"
#include <chrono>
#include <dlfcn.h>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sys/resource.h>
int main(int argc, char **argv) try {
    if (argc != 9)
        throw std::invalid_argument(
            "Use LIBRARY N K MODEL FIRST_SEED COUNT REPETITIONS HELICITY_TSV");
    int n = std::stoi(argv[2]), k = std::stoi(argv[3]), m = std::stoi(argv[4]),
        count = std::stoi(argv[6]), repeats = std::stoi(argv[7]);
    if (n < 4 || n > 9 || k < 1 || 2 * k > n || (m != 4 && m != 5) || count < 1 || repeats < 1)
        throw std::invalid_argument("Invalid process, model number or sample size");
    auto lib = dlopen(argv[1], RTLD_LOCAL | RTLD_NOW);
    if (!lib)
        throw std::runtime_error(dlerror());
    auto words = (const int *)dlsym(lib, "model_words");
    auto constants = (const ldouble *)dlsym(lib, "model_constants");
    if (!words || !constants)
        throw std::runtime_error("Missing model data");
    qed_rate::family model(n, k, words, constants);
    unsigned first = std::stoul(argv[5]);
    std::ofstream helicity_file(argv[8]);
    helicity_file.exceptions(std::ios::badbit | std::ios::failbit);
    helicity_file << std::setprecision(18)
                  << "legs\tpairs\tmodel\tseed\tall_incoming_mask\tmassive_spin_sum_raw\n";
    std::vector<ldouble> masses(n);
    std::fill_n(masses.begin(), 2 * k, 1);
    std::cout << "legs\tpairs\tmodel\tseed\trate\tseconds\n" << std::setprecision(18);
    auto warm = hepcat::validation::sample_point(masses, first - 1);
    auto warm_rate = model.rate(warm);
    if (!(warm_rate > 0 && std::isfinite(warm_rate)))
        throw std::runtime_error("Bad warmup");
    for (int i = 0; i < count; ++i) {
        auto pt = hepcat::validation::sample_point(masses, first + i);
        std::vector<ldouble> polarized(1 << (n - 2 * k));
        ldouble rate = 0;
        auto start = std::chrono::steady_clock::now();
        for (int j = 0; j < repeats; ++j)
            rate += model.rate(pt, &polarized);
        auto seconds =
            std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count() /
            repeats;
        rate /= repeats;
        if (!(rate > 0 && std::isfinite(rate)))
            throw std::runtime_error("Nonfinite model result");
        for (size_t mask = 0; mask < polarized.size(); ++mask)
            helicity_file << n << "\t" << k << "\t" << m << "\t" << first + i << "\t" << mask
                          << "\t" << polarized[mask] << "\n";
        std::cout << n << "\t" << k << "\t" << m << "\t" << first + i << "\t" << rate << "\t"
                  << seconds << std::endl;
    }
    struct rusage usage{};
    if (getrusage(RUSAGE_SELF, &usage))
        throw std::runtime_error("getrusage");
#if defined(__APPLE__)
    auto bytes = usage.ru_maxrss;
#elif defined(__linux__)
    auto bytes = usage.ru_maxrss * 1024L;
#else
#error Verify the platform units for getrusage ru_maxrss
#endif
    std::cerr << "peak_rss_bytes " << bytes << "\n";
} catch (const std::exception &e) {
    std::cerr << e.what() << "\n";
    return 1;
}
