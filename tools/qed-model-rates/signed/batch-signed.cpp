#include "fast-signed.hpp"
#include "validation_dirac_current.hpp"
#include <algorithm>
#include <chrono>
#include <dlfcn.h>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <optional>
using namespace hepcat;
using namespace hepcat::validation;
using namespace signed_fast;
using stamp = std::chrono::steady_clock;

int main(int argc, char **argv) try {
    if (argc != 10)
        throw std::invalid_argument(
            "Use MODULE_FILE LEGS PAIRS MODEL NEGATIVES FIRST COUNT CHECK_SCALAR REF_CACHE_OR_DASH");
    int n = std::stoi(argv[2]), k = std::stoi(argv[3]), m = std::stoi(argv[4]), h = std::stoi(argv[5]);
    uint64_t first = std::stoull(argv[6]), count = std::stoull(argv[7]), check = std::stoul(argv[8]);
    if (count == 0 || k < 1 || k * 2 > n || n > 9 || n < 4 || h < 0 || h > n - 2 * k)
        throw std::invalid_argument("Invalid row");
    auto dll = std::filesystem::path(argv[1]);
    auto lib = dlopen(dll.c_str(), RTLD_LOCAL | RTLD_NOW);
    if (!lib)
        throw std::runtime_error(dlerror());
    auto words = (const int *)dlsym(lib, "model_words");
    auto constants = (const ldouble *)dlsym(lib, "model_constants");
    if (!words || !constants)
        throw std::runtime_error("Absent model program");
    family compiled(n, k, words, constants);
    program simd(plan(compiled.rows.at(h)));
    std::vector<int> roles;
    for (int i = 0; i < k; ++i) {
        roles.push_back(1);
        roles.push_back(-1);
    }
    if (k == 2)
        std::swap(roles[2], roles[3]);
    roles.insert(roles.end(), n - 2 * k - h, 2);
    roles.insert(roles.end(), h, -2);
    dirac_current::recursion independent(roles);
    std::vector<real> masses(n);
    std::fill_n(masses.begin(), 2 * k, 1);
    std::string reference = argv[9];
    bool cache = (reference != "-");
    std::ifstream readref;
    std::ofstream writeref;
    std::string tmp = reference + ".partial";
    if (cache && std::filesystem::exists(reference)) {
        if (std::filesystem::file_size(reference) != count * sizeof(complex))
            throw std::runtime_error("Incomplete Dirac cache");
        readref.open(reference, std::ios::binary);
        if (!readref)
            throw std::runtime_error("Cannot open Dirac cache");
    } else if (cache) {
        writeref.open(tmp, std::ios::binary);
        if (!writeref)
            throw std::runtime_error("Cannot save Dirac cache");
    }
    double worst = -1, scalarworst = 0, last_good = 0;
    uint64_t worst_seed = 0, flags = 0;
    complex xm, xf;
    double tref = 0, tmodel = 0, tdraw = 0;
    auto now = []() { return stamp::now(); };
    auto secs = [](auto a, auto b) { return std::chrono::duration<double>(b - a).count(); };
    for (uint64_t j = 0; j < count; j += batch) {
        auto t0 = now();
        std::array<point, batch> p;
        auto valid = std::min(uint64_t(batch), count - j);
        for (size_t i = 0; i < valid; ++i)
            p[i] = sample_point(masses, first + j + i);
        for (int i = valid; i < batch; ++i)
            p[i] = p[valid - 1];
        auto t1 = now();
        auto values = simd.evaluate(p, k * 2);
        auto t2 = now();
        std::array<complex, batch> refs;
        if (readref.is_open()) {
            readref.read((char *)refs.data(), sizeof(complex) * valid);
            if (!readref)
                throw std::runtime_error("Damaged Dirac cache");
        } else {
            for (size_t i = 0; i < valid; ++i)
                refs[i] = independent(p[i], 1.L / 3, dirac_current::gauge::independent);
            if (writeref.is_open())
                writeref.write((char *)refs.data(), sizeof(complex) * valid);
        }
        auto t3 = now();
        tdraw += secs(t0, t1);
        tmodel += secs(t1, t2);
        tref += secs(t2, t3);
        for (size_t i = 0; i < valid; ++i) {
            auto x = values[i], y = refs[i];
            auto seed = first + j + i, offset = j + i;
            auto rel = [](complex a, complex b) {
                return std::abs(a - b) / std::max(std::abs(a), std::abs(b));
            };
            if (offset < check) {
                auto brute = compiled.signed_canonical(p[i], h);
                auto e = rel(brute, x);
                if (!(e < 1e-8))
                    throw std::runtime_error("compiled versus batched model mismatch at seed " +
                                             std::to_string(seed) + " relative=" + std::to_string(e));
                scalarworst = std::max(double(e), scalarworst);
            }
            auto d = rel(x, y);
            if (!std::isfinite(d))
                d = INFINITY;
            if (d > worst) {
                worst = d;
                worst_seed = seed;
                xm = x;
                xf = y;
            }
            if (d > 1e-7) {
                ++flags;
                std::cerr << std::setprecision(17) << "FLAG " << n << ' ' << k << ' ' << h << ' ' << m << ' '
                          << seed << ' ' << d << ' ' << x << ' ' << y << std::endl;
            } else
                last_good = std::max(last_good, double(d));
        }
    }
    if (writeref.is_open()) {
        writeref.close();
        if (!writeref)
            throw std::runtime_error("Incomplete cache write");
        std::filesystem::rename(tmp, reference);
    }
    std::cout << std::setprecision(17) << n << '\t' << k << '\t' << h << '\t' << m << '\t' << first << '\t'
              << count << '\t' << worst << '\t' << worst_seed << '\t' << flags << '\t' << xm.real() << '\t'
              << xm.imag() << '\t' << xf.real() << '\t' << xf.imag() << '\t' << scalarworst << '\t'
              << tdraw + tref + tmodel << '\t' << tdraw << '\t' << tref << '\t' << tmodel << '\t' << last_good
              << '\t' << simd.total << '\t' << simd.vals.size() << std::endl;
} catch (std::exception const &e) {
    std::cerr << e.what() << '\n';
    return 2;
}
