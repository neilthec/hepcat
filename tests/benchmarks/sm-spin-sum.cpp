// Time a generated SPINAS process against an exhaustive sum at the same points.
// From the checkout root, set project to the exported directory and spinas to
// the SPINAS checkout. Match the library ABI (omit WITH_LONG_DOUBLE for double).
/*
   c++ -O3 -std=c++17 -DWITH_LONG_DOUBLE -DPROCESS=sm6 -I"$project" -I"$spinas/include" \
     tests/benchmarks/sm-spin-sum.cpp "$project/process.cpp" "$spinas/build/libspinas.a" -ldl -o "$project/bench"
   "$project/bench" "$project/benchmark-spins.tsv" 128 5 0
*/
// Optionally append the path to libhepcat_madgraph.so for this exact process.
// Alternatively append --fixed instead of a library to check and time
// the massive spin sum for every fixed massless helicity separately.
// With that library, append --summed-only for a long timing sweep after the
// exhaustive check. This still compares amp2 to MadGraph at every point.
// Use HEPCAT's standalone MadGraph bridge with matched parameters, zero widths
// and the original parameter card in place. The reference only checks the sum.
// For larger projects, substitute the CMake-built process archive for process.cpp.
// The first line of benchmark-spins.tsv gives the multiplier in amp2(). Each
// subsequent line lists one physical spin assignment in twice-spin units.
// amp_squared includes the coherent color sum. Both timings include set_momenta.
#include "process.hpp"
#include <algorithm>
#include <array>
#include <charconv>
#include <chrono>
#include <cmath>
#include <dlfcn.h>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <memory>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#ifndef PROCESS
#define PROCESS sm6
#endif
using Process = hepcat_generated::PROCESS;
using Spins = Process::Spins;

namespace {
unsigned number(const std::string& s) {
    unsigned x{};
    const auto end = s.data() + s.size();
    auto parsed = std::from_chars(s.data(), end, x);
    if (parsed.ec != std::errc{} || parsed.ptr != end)
        throw std::invalid_argument("Expected an unsigned integer, got " + s);
    return x;
}

struct Inventory {
    ldouble normalization;
    std::vector<Spins> states;

    explicit Inventory(const char* path) {
        std::ifstream input(path);
        if (!(input >> normalization) || !std::isfinite(normalization) || normalization <= 0)
            throw std::runtime_error("Missing spin inventory or bad normalization");
        std::array<std::set<int>, Process::leg_count> values;
        std::set<Spins> seen;
        for (std::string line; std::getline(input, line);) {
            std::istringstream row(line);
            if ((row >> std::ws).eof()) continue;
            Spins s{};
            for (size_t i = 0; i < s.size(); ++i) {
                if (!(row >> s[i])) throw std::runtime_error("Invalid spin row");
                values[i].insert(s[i]);
            }
            if (!(row >> std::ws).eof() || !seen.insert(s).second)
                throw std::runtime_error("Extra spin labels or repeated assignment");
            states.push_back(s);
        }
        size_t combinations = 1;
        for (const auto& v : values) combinations *= v.size();
        if (states.empty() || states.size() != combinations)
            throw std::runtime_error("Missing spin combinations");
    }

    ldouble explicit_sum(const Process& process) const {
        ldouble result = 0;
        for (const auto& s : states) result += process.amp_squared(s);
        return result;
    }
};

// Keep older exported projects usable for the ordinary summed benchmark.
template <class P>
auto fixed_sum(const P& p, const Spins& h, int) -> decltype(p.fixed_helicity_spin_sum(h)) {
    return p.fixed_helicity_spin_sum(h);
}
template <class P>
ldouble fixed_sum(const P&, const Spins&, long) {
    throw std::runtime_error("This export has no optimized fixed-helicity spin sum");
}

// The standalone bridge accepts the two incoming legs first, then all
// remaining legs in export order. It returns an unnormalized spin/color sum.
struct MadGraph {
    using Evaluate = void (*)(const double*, double*);
    std::unique_ptr<void, int (*)(void*)> library;
    Evaluate evaluate;
    std::vector<std::array<double, 4 * Process::leg_count>> momenta;

    explicit MadGraph(const char* path) : library(dlopen(path, RTLD_NOW | RTLD_LOCAL), dlclose) {
        if (!library) throw std::runtime_error(dlerror());
        auto init = reinterpret_cast<int (*)()>(dlsym(library.get(), "hepcat_mg_initialize"));
        evaluate = reinterpret_cast<Evaluate>(dlsym(library.get(), "hepcat_mg_evaluate_sum"));
        if (!init || !evaluate || init() != 0)
            throw std::runtime_error("Cannot initialize the MadGraph spin-sum bridge");
    }

    void append(Process::Momenta& point) {
        // Round once so both engines receive exactly the same components.
        auto& flat = momenta.emplace_back();
        size_t index = 0;
        auto copy = [&](size_t i) {
            for (auto& x : point[i]) {
                x = static_cast<double>(x);
                flat[index++] = x;
            }
        };
        const auto beams = Process::incoming_legs();
        for (auto i : beams) copy(i);
        for (size_t i = 0; i < point.size(); ++i)
            if (i != beams[0] && i != beams[1]) copy(i);
    }

    double raw_sum(size_t index) const {
        double value = std::numeric_limits<double>::quiet_NaN();
        evaluate(momenta[index].data(), &value);
        return value;
    }
};

double median(std::vector<double> x) {
    std::sort(x.begin(), x.end());
    return (x[x.size()/2] + x[(x.size()-1)/2]) / 2;
}
} // namespace

int main(int argc, char** argv) try {
    const bool summed_only = argc == 7 && std::string(argv[6]) == "--summed-only";
    const bool fixed = argc == 6 && std::string(argv[5]) == "--fixed";
    if (argc < 2 || (argc > 6 && !summed_only))
        throw std::invalid_argument("Usage: bench SPINS.tsv [POINTS [SWEEPS [OFFSET [--fixed | MG_LIBRARY [--summed-only]]]]]");
    const unsigned count = argc > 2 ? number(argv[2]) : 128;
    const unsigned sweeps = argc > 3 ? number(argv[3]) : 5;
    const unsigned offset = argc > 4 ? number(argv[4]) : 0;
    if (!count || !sweeps || offset > std::numeric_limits<unsigned>::max() - count)
        throw std::invalid_argument("Invalid point range or sweep count");
    const Inventory inventory(argv[1]);
    auto mg = argc >= 6 && !fixed ? std::make_unique<MadGraph>(argv[5]) : nullptr;
    auto process = std::make_unique<Process>();
    process->set_widths_enabled(false);
    std::map<Spins, std::vector<Spins>> rows;
    if (fixed) {
        for (const auto& state : inventory.states) {
            auto h = state;
            for (size_t j = 0; j < h.size(); ++j)
                if (process->masses()[j] != 0) h[j] = 0;
            rows[h].push_back(state);
        }
    }
    const auto explicit_row = [&](const std::vector<Spins>& states) {
        ldouble total = 0;
        for (const auto& state : states) total += process->amp_squared(state);
        return total;
    };
    const auto incoming = Process::incoming_legs();
    const auto energy = hepcat_spinas::example_center_of_mass_energy(process->masses(), incoming);
    std::vector<Process::Momenta> points;
    points.reserve(count);
    ldouble worst = 0, mg_worst = 0;
    for (unsigned i = offset; i < offset + count; ++i) {
        points.push_back(hepcat_spinas::make_example_momenta(process->masses(), incoming, energy, i));
        if (mg) mg->append(points.back());
        process->set_momenta(points.back());
        auto check = [&](const char* name, ldouble expected, ldouble actual, ldouble tolerance) {
            const auto scale = std::max(std::abs(expected), std::abs(actual));
            const auto error = scale == 0 ? 0 : std::abs(actual - expected) / scale;
            if (!std::isfinite(expected) || !std::isfinite(actual) || expected < 0 || actual < 0 || error > tolerance) {
                std::cerr << std::setprecision(18) << name << " mismatch at point " << i
                          << ", expected " << expected << ", observed " << actual << '\n';
                throw std::runtime_error("Spin sum failed validation");
            }
            return error;
        };
        if (fixed) {
            for (const auto& [h, states] : rows)
                worst = std::max(worst, check("fixed_helicity_spin_sum", explicit_row(states),
                                             fixed_sum(*process, h, 0), 1e-10L));
            continue;
        }
        const auto rate = process->amp2();
        if (!summed_only) {
            const auto raw = inventory.explicit_sum(*process);
            worst = std::max(worst, check("spin_sum", raw, process->spin_sum(), 1e-10L));
            worst = std::max(worst, check("amp2", raw * inventory.normalization, rate, 1e-10L));
        }
        if (mg) mg_worst = std::max(mg_worst, check("MadGraph", rate,
            inventory.normalization * mg->raw_sum(i - offset), 1e-7L));
    }
    // The validation pass warms every path. Rotate sweep order.
    const unsigned methods = mg && !summed_only ? 3 : 2;
    std::vector<double> times[3];
    long double checksum[3]{};
    for (unsigned sweep = 0; sweep < sweeps; ++sweep) {
        for (unsigned pass = 0; pass < methods; ++pass) {
            const unsigned method = (sweep + pass) % methods + unsigned(summed_only);
            ldouble total = 0;
            const auto start = std::chrono::steady_clock::now();
            if (fixed) {
                // The validator sets the momenta once per row and point.
                for (const auto& [h, states] : rows)
                    for (const auto& p : points) {
                        process->set_momenta(p);
                        total += method ? fixed_sum(*process, h, 0) : explicit_row(states);
                    }
            } else if (method == 2) {
                for (unsigned i = 0; i < count; ++i)
                    total += inventory.normalization * mg->raw_sum(i);
            } else {
                for (const auto& p : points) {
                    process->set_momenta(p);
                    total += method == 1 ? process->amp2() : inventory.normalization * inventory.explicit_sum(*process);
                }
            }
            const auto elapsed = std::chrono::steady_clock::now() - start;
            times[method].push_back(std::chrono::duration<double, std::micro>(elapsed).count() / count);
            checksum[method] += total;
        }
    }
    const auto generated = median(times[1]);
    if (summed_only) {
        const auto reference = median(times[2]);
        std::cout << "points\tsweeps\toffset\tstates\tamp2_us\tmg_us\tmg_over_amp2\tmg_max_relative_error"
                     "\tamp2_checksum\tmg_checksum\n" << std::setprecision(12)
                  << count << '\t' << sweeps << '\t' << offset << '\t' << inventory.states.size() << '\t'
                  << generated << '\t' << reference << '\t' << reference / generated << '\t' << mg_worst
                  << '\t' << checksum[1] << '\t' << checksum[2] << '\n';
        return 0;
    }
    const auto base = median(times[0]);
    std::cout << "points\tsweeps\toffset\tstates\tmax_relative_error\texplicit_us\t"
              << (fixed ? "fixed_us\tspeedup\texplicit_checksum\tfixed_checksum"
                        : "amp2_us\tspeedup\texplicit_checksum\tamp2_checksum");
    if (mg) std::cout << "\tmg_us\tmg_over_amp2\tmg_max_relative_error\tmg_checksum";
    std::cout << '\n' << std::setprecision(12) << count << '\t' << sweeps << '\t' << offset << '\t'
              << inventory.states.size() << '\t' << worst << '\t' << base << '\t' << generated
              << '\t' << base / generated << '\t' << checksum[0] << '\t' << checksum[1];
    if (mg) {
        const auto reference = median(times[2]);
        std::cout << '\t' << reference << '\t' << reference / generated << '\t' << mg_worst << '\t' << checksum[2];
    }
    std::cout << '\n';
    return 0;
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
