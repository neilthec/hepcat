// Compare direct execution of a freshly sewn amplitude with HEPCAT's compiled
// SPINAS process. Run from the checkout root, using the same SPINAS ABI for both.
// See csource/README.md for building the HEPCAT and SPINAS libraries.
/*
  out=tests/results/graph-trial
  export HEPCAT_SPINAS_DIR="$PWD/../spinas"
  cmake -S csource -B "$out/tools" -DBUILD_TESTING=ON -DCMAKE_BUILD_TYPE=Release \
      -DSPINAS_ROOT="$HEPCAT_SPINAS_DIR"
  cmake --build "$out/tools" --target hepcat-spinas-graph
  "$out/tools/hepcat-spinas-graph" . qed2 "$out/points.tsv" 256 5 --batch --export "$out/project"
  cmake -S "$out/project" -B "$out/build" -DCMAKE_BUILD_TYPE=Release
  cmake --build "$out/build" --target replay
  "$out/build/replay" "$out/points.tsv" 5
*/
// Cases: qed2, qed4, qed5, qed6 (photon count), w4z, w4zz, w6z, ttZ3g, ttZ4g, tt3g3h.
// Omit --export to benchmark just the graph, without generating any C++.
// --export-graph NEW_PROJECT runs the same replay through a saved graph.
// --export-auto NEW_PROJECT lets HEPCAT choose. --expected-sums N sets the
// planned number of spin sums per row, independent of POINTS and SWEEPS.
// --polarized-only skips the full spin sum. --batch additionally checks and
// measures the batch spin sum. Optional --frozen EXPRESSIONS_DIR
// replays SM-7-point/construct.cpp's numbered expression graphs in label order.
// Use a new output file and a new project directory for each run. The separate
// replay binary checks the same points, physical spin states and colors. Timings
// include set_momenta and exclude point generation, correctness checks and I/O.
// Peak RSS is for the process, including graph preparation in the first run.
// External reference comparisons are separate from this implementation check.

#include "process_memory.hpp"
#ifdef HEPCAT_GRAPH_REPLAY
#include "process.hpp"
#else
#include "numerical.hpp"
#include "sewing_model.hpp"
#include "spinas-runtime.hpp"
#include "../SM-6-point/expression-archive.hpp"
#include <filesystem>
#endif

#include <algorithm>
#include <array>
#include <charconv>
#include <chrono>
#include <cmath>
#include <complex>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
using Clock = std::chrono::steady_clock;
double seconds(Clock::time_point start) {
    return std::chrono::duration<double>(Clock::now() - start).count();
}
unsigned positive(const std::string& s) {
    unsigned n{};
    auto r = std::from_chars(s.data(), s.data() + s.size(), n);
    if (r.ec != std::errc{} || r.ptr != s.data() + s.size() || !n)
        throw std::invalid_argument("Expected a positive integer, got " + s);
    return n;
}

#ifdef HEPCAT_GRAPH_REPLAY
#ifndef HEPCAT_GRAPH_PROCESS
#define HEPCAT_GRAPH_PROCESS graph_benchmark
#endif
using Process = hepcat_generated::HEPCAT_GRAPH_PROCESS;
using Momenta = Process::Momenta;
using Spins = Process::Spins;
using Colors = std::array<unsigned, Process::leg_count>;
#else
using Process = hepcat::numerical_process;
using Momenta = std::vector<std::array<ldouble, 4>>;
using Spins = std::vector<int>;
using Colors = std::vector<unsigned>;
#endif

struct Point {
    Momenta p;
    Spins spins;
    Colors colors;
    cdouble signed_amp{};
    ldouble squared{}, summed{};
};

// Generated color singlets have no color argument.
template <class P>
auto amplitude(P& process, const Point& pt, int) -> decltype(process.amp(pt.spins, pt.colors)) {
    return process.amp(pt.spins, pt.colors);
}
template <class P> auto amplitude(P& process, const Point& pt, long) -> decltype(process.amp(pt.spins)) {
    return process.amp(pt.spins);
}
void evaluate(Process& process, Point& pt, bool sum) {
    process.set_momenta(pt.p);
    pt.signed_amp = amplitude(process, pt, 0);
    pt.squared = process.amp_squared(pt.spins);
    if (sum)
        pt.summed = process.amp2();
    if (!std::isfinite(std::abs(pt.signed_amp)) || !std::isfinite(pt.squared) || pt.squared < 0 ||
        !std::isfinite(pt.summed) || (sum && pt.summed <= 0))
        throw std::runtime_error("Nonfinite result or invalid squared amplitude");
}

template <class Eval>
void measure(const char* name, const std::vector<Point>& points, unsigned sweeps, Eval eval) {
    std::vector<double> samples;
    cdouble checksum{};
    for (unsigned s = 0; s < sweeps; ++s) {
        const auto start = Clock::now();
        cdouble total{};
        for (const auto& pt : points)
            total += eval(pt);
        samples.push_back(seconds(start) * 1e6 / points.size());
        checksum += total;
    }
    std::sort(samples.begin(), samples.end());
    std::cout << name << "_us_per_point=" << (samples[sweeps / 2] + samples[(sweeps - 1) / 2]) / 2
              << " checksum=" << checksum << std::endl;
}
void benchmark(Process& process, const std::vector<Point>& points, unsigned sweeps, bool sum) {
    std::cout << "points=" << points.size() << " sweeps=" << sweeps
              << " precision_bits=" << std::numeric_limits<ldouble>::digits << std::endl;
    measure("signed", points, sweeps, [&](const Point& pt) {
        process.set_momenta(pt.p);
        return amplitude(process, pt, 0);
    });
    measure("color_sum", points, sweeps, [&](const Point& pt) {
        process.set_momenta(pt.p);
        return process.amp_squared(pt.spins);
    });
    if (sum)
        measure("amp2", points, sweeps, [&](const Point& pt) {
            process.set_momenta(pt.p);
            return process.amp2();
        });
    std::cout << "peak_rss_bytes=" << highWaterRSS() << std::endl;
}

#ifndef HEPCAT_GRAPH_REPLAY
namespace fs = std::filesystem;
using Legs = std::vector<std::string>;
void batch_benchmark(Process& process, const std::vector<Point>& points, unsigned sweeps) {
    std::vector<Momenta> momenta;
    momenta.reserve(points.size());
    for (const auto& pt : points)
        momenta.push_back(pt.p);
    std::vector<double> samples;
    ldouble worst = 0;
    for (unsigned s = 0; s < sweeps; ++s) {
        const auto start = Clock::now();
        const auto values = process.amp2_batch(momenta);
        samples.push_back(seconds(start) * 1e6 / points.size());
        if (values.size() != points.size())
            throw std::runtime_error("Incomplete batch result");
        for (std::size_t i = 0; i < points.size(); ++i) {
            const auto error = std::abs(values[i] - points[i].summed) / points[i].summed;
            if (!std::isfinite(error) || error > 1e-8L)
                throw std::runtime_error("Batch mismatch at point " + std::to_string(i));
            worst = std::max(worst, error);
        }
    }
    std::sort(samples.begin(), samples.end());
    std::cout << "batch_amp2_us_per_point=" << (samples[sweeps / 2] + samples[(sweeps - 1) / 2]) / 2
              << " max_batch_relative=" << worst << " batch_peak_rss_bytes=" << highWaterRSS() << std::endl;
}

Legs external(const std::string& name) {
    if (name == "qed2" || name == "qed4" || name == "qed5" || name == "qed6") {
        Legs result{"e", "E"};
        result.insert(result.end(), name.back() - '0', "A");
        return result;
    }
    if (name == "w4z")
        return {"W+", "W-", "Z", "W+", "W-"};
    if (name == "w4zz")
        return {"W+", "W-", "Z", "Z", "W+", "W-"};
    if (name == "w6z")
        return {"W+", "W-", "Z", "W+", "W+", "W-", "W-"};
    if (name == "ttZ3g")
        return {"t", "T", "Z", "G", "G", "G"};
    if (name == "ttZ4g")
        return {"t", "T", "Z", "G", "G", "G", "G"};
    if (name == "tt3g3h")
        return {"G", "G", "t", "T", "G", "h", "h", "h"};
    throw std::invalid_argument("Unknown process " + name);
}

std::vector<hepcat::spinas_component> prepare(const hepcat::model& m, const Legs& names,
                                              const fs::path& frozen) {
    const auto start = Clock::now();
    const auto inputs = hepcat::make_sewing_model(m);
    std::size_t count = 1;
    for (const auto& name : names)
        if (name == "A" || name == "G")
            count *= 2;
    std::vector<hepcat::spinas_component> family;
    for (std::size_t mask = 0; mask < count; ++mask) {
        auto legs = names;
        std::size_t bit = 1;
        for (auto& name : legs)
            if (name == "A" || name == "G") {
                name += mask & bit ? ".-" : ".+";
                bit <<= 1;
            }
        if (frozen.empty()) {
            std::size_t trees = 0;
            family.push_back({legs, hepcat::generation::sew_matched_trees(inputs.blocks, legs, trees)});
        } else {
            std::ifstream in(frozen / (std::to_string(mask) + ".expr"));
            hepcat::Algebra tree;
            const auto saved = hepcat::sm_catalog::read_expression(in, tree);
            Legs masses;
            for (const auto& leg : legs)
                masses.push_back(m.particle(leg).mass);
            if (legs != saved.particles || masses != saved.masses)
                throw std::runtime_error("Frozen external legs or masses disagree at " +
                                         std::to_string(mask));
            family.push_back({legs, hepcat::amp_expression(tree, saved.root, masses)});
        }
    }
    std::cout << (frozen.empty() ? "sewing_s=" : "read_s=") << seconds(start) << " helicities=" << count
              << " preparation_peak_rss_bytes=" << highWaterRSS() << std::endl;
    return family;
}

template <std::size_t N> std::vector<Point> samples(const Process& process, unsigned count) {
    const auto& project = process.project();
    const auto& m = process.masses();
    std::array<ldouble, N> masses;
    std::copy(m.begin(), m.end(), masses.begin());
    const auto energy = hepcat_spinas::example_center_of_mass_energy(masses, project.incoming);
    std::vector<Point> result(count);
    const auto gluons = std::count(project.color_dimensions.begin(), project.color_dimensions.end(), 8);
    for (unsigned i = 0; i < count; ++i) {
        auto& pt = result[i];
        const auto p = hepcat_spinas::make_example_momenta(masses, project.incoming, energy, i);
        pt.p.assign(p.begin(), p.end());
        const auto rows = project.helicities.size();
        pt.spins = project.helicities.at((i + rows / 3) % rows);
        pt.colors.assign(N, 0);
        // Sweep massive spin states separately for each massless helicity.
        auto index = i / rows;
        unsigned adjoint = 0;
        for (std::size_t j = 0; j < N; ++j) {
            if (masses[j] != 0) {
                const int rank = project.spin2[j];
                pt.spins[j] = 2 * int((index + j + i % rows) % (rank + 1)) - rank;
                index /= rank + 1;
            }
            // Diagonal and noncommuting generators with nonzero matrix elements
            // between the chosen quark colors. Indices are zero based.
            if (project.color_dimensions[j] == 8)
                pt.colors[j] = i % 2 ? adjoint++ % (gluons % 2 ? 3 : 2) : 7;
        }
    }
    return result;
}

void save(const fs::path& output, const std::vector<Point>& points, bool sum) {
    std::ofstream out(output);
    out.exceptions(std::ios::failbit | std::ios::badbit);
    out << std::setprecision(std::numeric_limits<ldouble>::max_digits10) << "HEPCAT-graph-v1\t"
        << std::numeric_limits<ldouble>::digits << '\t' << points.front().p.size() << '\t' << points.size()
        << '\t' << sum << '\n';
    for (const auto& pt : points) {
        for (const auto& leg : pt.p)
            for (auto x : leg)
                out << x << '\t';
        for (auto x : pt.spins)
            out << x << '\t';
        for (auto x : pt.colors)
            out << x << '\t';
        out << pt.signed_amp.real() << '\t' << pt.signed_amp.imag() << '\t' << pt.squared;
        if (sum)
            out << '\t' << pt.summed;
        out << '\n';
    }
    out.close();
}

int run(int argc, char** argv) {
    constexpr auto usage = "bench ROOT CASE OUTPUT.tsv POINTS SWEEPS [--polarized-only|--batch] "
                           "[--frozen EXPRESSIONS_DIR] [--export NEW_PROJECT|--export-graph NEW_PROJECT|"
                           "--export-auto NEW_PROJECT] [--expected-sums N]";
    if (argc < 6)
        throw std::invalid_argument(usage);
    const fs::path root = fs::canonical(argv[1]), output = argv[3];
    const std::string name = argv[2];
    const auto count = positive(argv[4]), sweeps = positive(argv[5]);
    bool sum = true, batch = false, expected_given = false;
    hepcat::spinas_export_options opts;
    fs::path frozen, target;
    for (int i = 6; i < argc; ++i) {
        const std::string opt = argv[i];
        if (opt == "--polarized-only" && !batch)
            sum = false;
        else if (opt == "--batch" && sum)
            batch = true;
        else if (opt == "--frozen" && i + 1 < argc)
            frozen = fs::canonical(argv[++i]);
        else if (opt == "--expected-sums" && i + 1 < argc && !expected_given) {
            const std::string s = argv[++i];
            const auto r = std::from_chars(s.data(), s.data() + s.size(), opts.expected_spin_sums);
            if (r.ec != std::errc{} || r.ptr != s.data() + s.size())
                throw std::invalid_argument("Expected a nonnegative spin sum count, got " + s);
            expected_given = true;
        } else if ((opt == "--export" || opt == "--export-graph" || opt == "--export-auto") &&
                   i + 1 < argc && target.empty()) {
            if (opt == "--export") opts.numerical_method = hepcat::NumericalMethod::Compiled;
            if (opt == "--export-graph") opts.numerical_method = hepcat::NumericalMethod::Graph;
            target = fs::absolute(argv[++i]);
        } else
            throw std::invalid_argument(usage);
    }
    if (expected_given && target.empty())
        throw std::invalid_argument("--expected-sums requires an export");
    if (fs::exists(output) || (!target.empty() && fs::exists(target)))
        throw std::invalid_argument("Use new paths for the data file and generated project");
    const auto legs = external(name);
    const bool qed = name.rfind("qed", 0) == 0;
    std::cout << "case=" << name << " backend=graph widths=off" << std::endl;
    const hepcat::model model(root / "models", qed ? 3 : 1, qed ? "QED" : "SM");
    const auto family = prepare(model, legs, frozen);
    opts.name = "graph_benchmark";
    opts.runtime_directory = root / "source/internal/export";
    const auto* spinas = std::getenv("HEPCAT_SPINAS_DIR");
    opts.spinas_directory = spinas && *spinas ? fs::absolute(spinas) : root.parent_path() / "spinas";
    {
        const auto start = Clock::now();
        Process process(model, family, opts);
        process.set_widths_enabled(false);
        std::cout << "planning_s=" << seconds(start) << " operations=" << process.operation_count()
                  << " projected_rows=" << process.projected_rows() << std::endl;
        if (!process.project().complete_helicities || process.project().helicities.size() != family.size())
            throw std::runtime_error("Incomplete helicity inventory");
        std::vector<Point> points;
        switch (process.masses().size()) {
        case 4:
            points = samples<4>(process, count);
            break;
        case 5:
            points = samples<5>(process, count);
            break;
        case 6:
            points = samples<6>(process, count);
            break;
        case 7:
            points = samples<7>(process, count);
            break;
        case 8:
            points = samples<8>(process, count);
            break;
        default:
            throw std::runtime_error("Unsupported multiplicity");
        }
        for (auto& pt : points)
            evaluate(process, pt, sum);
        save(output, points, sum);
        benchmark(process, points, sweeps, sum);
        std::cout << "workspace_bytes=" << process.workspace_bytes() << std::endl;
        if (batch) {
            batch_benchmark(process, points, sweeps);
            std::cout << "batch_workspace_bytes=" << process.workspace_bytes() << std::endl;
        }
    }
    if (!target.empty()) {
        const auto start = Clock::now();
        const auto project = hepcat::write_spinas_process(target, model, family, opts);
        const bool export_graph = project.numerical_method == hepcat::NumericalMethod::Graph;
        std::cout << (export_graph ? "graph_export_s=" : "compiled_source_generation_s=") << seconds(start)
                  << "\nexport_method=" << (export_graph ? "graph" : "compiled")
                  << " expected_sums=" << opts.expected_spin_sums
                  << " source_bytes=" << fs::file_size(target / "process.cpp")
                  << " graph_bytes=" << (export_graph ? fs::file_size(target / "process.hcg") : 0) << std::endl;
        fs::copy_file(root / "tests/benchmarks/spinas-graph.cpp", target / "replay.cpp");
        fs::copy_file(root / "csource/process_memory.hpp", target / "process_memory.hpp");
        std::ofstream extra(target / "external.cmake");
        extra.exceptions(std::ios::failbit | std::ios::badbit);
        extra << "add_executable(replay replay.cpp)\n"
                 "target_compile_definitions(replay PRIVATE HEPCAT_GRAPH_REPLAY"
              << (export_graph ? " HEPCAT_SAVED_GRAPH" : "")
              << ")\n"
                 "target_link_libraries(replay PRIVATE graph_benchmark_process)\n";
        extra.close();
    }
    return 0;
}
#else
int run(int argc, char** argv) {
    if (argc != 3)
        throw std::invalid_argument("replay OUTPUT.tsv SWEEPS");
    const auto sweeps = positive(argv[2]);
    std::ifstream in(argv[1]);
    std::string magic;
    unsigned digits, legs, count;
    bool sum;
    if (!(in >> magic >> digits >> legs >> count >> sum) || magic != "HEPCAT-graph-v1" ||
        digits != std::numeric_limits<ldouble>::digits || legs != Process::leg_count || !count)
        throw std::runtime_error("Bad point header, multiplicity or SPINAS precision");
    auto process = std::make_unique<Process>();
    process->set_widths_enabled(false);
    std::vector<Point> points(count);
    constexpr ldouble tolerance = 1e-8L;
    ldouble signed_error{}, squared_error{}, summed_error{}, scaled_error{};
    std::size_t nonzero = 0, roundoff_count = 0;
    for (unsigned i = 0; i < count; ++i) {
        auto& pt = points[i];
        for (auto& leg : pt.p)
            for (auto& x : leg)
                in >> x;
        for (auto& x : pt.spins)
            in >> x;
        for (auto& x : pt.colors)
            in >> x;
        ldouble real{}, imag{}, squared{}, summed{};
        in >> real >> imag >> squared;
        if (sum)
            in >> summed;
        if (!in || !std::isfinite(real) || !std::isfinite(imag) || !std::isfinite(squared) ||
            !std::isfinite(summed) || squared < 0 || (sum && summed <= 0))
            throw std::runtime_error("Invalid graph record at point " + std::to_string(i));
        evaluate(*process, pt, sum);
        if (std::abs(pt.signed_amp) > 0)
            ++nonzero;
        auto relative = [](ldouble diff, ldouble scale) { return scale ? diff / scale : ldouble(0); };
        const cdouble ref(real, imag);
        const auto da = std::abs(ref - pt.signed_amp),
                   scale = std::max(std::abs(ref), std::abs(pt.signed_amp));
        const auto ds = std::abs(squared - pt.squared), square = std::max(squared, pt.squared);
        const auto amplitude_scale = std::sqrt(std::max(summed, pt.summed));
        signed_error = std::max(signed_error, relative(da, scale));
        squared_error = std::max(squared_error, relative(ds, square));
        if (sum) {
            scaled_error = std::max(scaled_error, da / amplitude_scale);
            summed_error = std::max(summed_error, std::abs(summed - pt.summed) / std::max(summed, pt.summed));
        }
        // An individual spin state can vanish by cancellation. Retain the
        // raw relative residual, with a roundoff allowance in amplitude units
        // from the full sum. A polarized-only run has no such allowance.
        const ldouble floor = 128 * std::numeric_limits<ldouble>::epsilon() * amplitude_scale;
        if (da > tolerance * scale || ds > tolerance * square)
            ++roundoff_count;
        if (da > tolerance * scale + floor ||
            ds > tolerance * square + floor * (2 * std::sqrt(square) + floor) || summed_error > tolerance) {
            std::cerr << std::setprecision(std::numeric_limits<ldouble>::max_digits10) << "point=" << i
                      << " graph=" << ref << " compiled=" << pt.signed_amp << " color_sum=" << squared << ','
                      << pt.squared << " amp2=" << summed << ',' << pt.summed << '\n';
            throw std::runtime_error("Compiled replay mismatch");
        }
    }
    if (!(in >> std::ws).eof() || !nonzero)
        throw std::runtime_error("Trailing records or no nonzero signed comparisons");
#ifdef HEPCAT_SAVED_GRAPH
    std::cout << "backend=saved_graph";
#else
    std::cout << "backend=compiled";
#endif
    std::cout << " widths=off nonzero=" << nonzero << " max_signed_relative=" << signed_error
              << " max_color_sum_relative=" << squared_error;
    if (sum)
        std::cout << " max_amp2_relative=" << summed_error << " max_signed_over_sqrt_amp2=" << scaled_error
                  << " used_roundoff_allowance=" << roundoff_count;
    std::cout << std::endl;
    benchmark(*process, points, sweeps, sum);
    return 0;
}
#endif
} // namespace

int main(int argc, char** argv) try { return run(argc, argv); } catch (const std::exception& e) {
    std::cerr << "spinas-graph: " << e.what() << '\n';
    return 1;
}
