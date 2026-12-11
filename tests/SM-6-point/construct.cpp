// From the HEPCAT root:
//   cmake -S tests/SM-6-point -B tests/results/build-sm-six -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=OFF
//   cmake --build tests/results/build-sm-six --target hepcat-sm-six-point --parallel 2
//   tests/results/build-sm-six/hepcat-sm-six-point . tests/results/sm-six-first 100000 861811 2 h h h h h h
// The last six arguments are all-incoming particle labels, including helicities for massless vectors.
// Each invocation needs a new output directory. NATIVE_PASS includes signed Feynman validation.
// For a paired 4-, 5- or 6-point benchmark, insert --method ordinary or
// --method sewing before the all-incoming legs and use a fresh process per method.

#include "hepcat.hpp"
#include "process_memory.hpp"
#include "residue.hpp"
#include "../construction-progress.hpp"

#include <algorithm>
#include <charconv>
#include <chrono>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string_view>

namespace fs = std::filesystem;
using namespace hepcat;

namespace {
const char* method_name(reconstruction_method method) {
    switch (method) {
        case reconstruction_method::automatic: return "auto";
        case reconstruction_method::ordinary: return "ordinary";
        case reconstruction_method::ordered: return "ordered";
        case reconstruction_method::sewing: return "sewing";
    }
    throw std::logic_error("Unknown reconstruction method");
}

reconstruction_method parse_method(std::string_view name) {
    for (const auto method : {reconstruction_method::automatic, reconstruction_method::ordinary,
                              reconstruction_method::ordered, reconstruction_method::sewing})
        if (name == method_name(method)) return method;
    throw std::invalid_argument("Unknown construction method: " + std::string(name));
}

template<class T> T integer(std::string_view text) {
    T value{};
    const auto end = text.data() + text.size();
    const auto parsed = std::from_chars(text.data(), end, value);
    if (parsed.ec != std::errc{} || parsed.ptr != end)
        throw std::invalid_argument("Invalid unsigned integer: " + std::string(text));
    return value;
}

void write_text(const fs::path& path, const std::string& text) {
    std::ofstream out(path);
    out.exceptions(std::ios::badbit | std::ios::failbit);
    out << text;
    out.close();
}

void save_checks(const fs::path& dir, const validation_report& report) {
    std::ostringstream out;
    out << "Seed " << report.seed << ", requested points " << report.requested << '\n';
    notebook_output::print_validation(report, out);
    out << "\nKind\tLabel\tStatus\tSamples\tDetail\n";
    for (const auto& r : report.checks)
        out << r.kind << '\t' << r.label << '\t' << notebook_output::status(r.status) << '\t'
            << r.samples << '\t' << r.detail << '\n';
    out << "\nKind\tStatus\tCompared\tNonzero\tFailures\tMaximumAbsolute\tMaximumRelative"
           "\tReplays\tReplayMaximumAbsolute\tReplayMaximumRelative\tFirstOutlierSeed\tFirstFailureSeed\tDetail\n"
        << std::setprecision(std::numeric_limits<long double>::max_digits10);
    for (const auto& r : report.numerical)
        out << r.kind << '\t' << notebook_output::status(r.status) << '\t' << r.compared << '\t'
            << r.nonzero << '\t' << r.failures << '\t' << r.max_absolute_error << '\t' << r.max_relative_error
            << '\t' << r.replays << '\t' << r.max_replay_absolute_error << '\t' << r.max_replay_relative_error
            << '\t' << (r.first_raw_outlier_seed ? std::to_string(*r.first_raw_outlier_seed) : "")
            << '\t' << (r.first_failure_seed ? std::to_string(*r.first_failure_seed) : "") << '\t' << r.detail << '\n';
    write_text(dir / "validation.txt", out.str());
}
}

int main(int argc, char** argv) try {
    if (argc < 10)
        throw std::invalid_argument("Usage: hepcat-sm-six-point CHECKOUT NEW_OUTPUT POINTS SEED WORKERS [--method auto|ordinary|ordered|sewing] LEG...");
    const auto root = fs::canonical(argv[1]);
    const auto output = fs::absolute(argv[2]);
    construct_options options;
    options.validation.points = integer<std::size_t>(argv[3]);
    options.validation.seed = integer<std::uint64_t>(argv[4]);
    options.workers = integer<std::size_t>(argv[5]);
    if (!options.workers || options.validation.points < 10000)
        throw std::invalid_argument("Specify at least one worker and at least 10000 validation points");
    int first_leg = 6;
    if (std::string_view(argv[first_leg]) == "--method") {
        options.method = parse_method(argv[first_leg + 1]);
        first_leg += 2;
    }
    const std::vector<std::string> legs(argv + first_leg, argv + argc);
    if (legs.size() < 4 || legs.size() > 6)
        throw std::invalid_argument("Specify four, five or six all-incoming particle labels");
    if (!fs::create_directories(output))
        throw std::runtime_error("Output already exists: " + output.string());
    write_text(output / "status", "INCOMPLETE\n");
    std::ostringstream inputs;
    inputs << "All-incoming legs";
    for (const auto& leg : legs) inputs << ' ' << leg;
    inputs << "\nCheckout " << root << "\nVertex model 1, factorization model 2, validation model tests/reference-models/calchep/1"
           << "\nSeed " << *options.validation.seed << "\nPoints " << options.validation.points
           << "\nWorkers " << options.workers << "\nRequested method " << method_name(options.method) << '\n';
    write_text(output / "inputs.txt", inputs.str());
    std::cout << inputs.str() << "Output " << output << std::endl;

    model vertices(root / "models", 1, "SM"), cuts(root / "models", 2, "SM");
    amplitude process(legs, vertices, cuts);
    process.set_feynman_model(model(root / "tests/reference-models/calchep", 1, "Feynman"));
    using clock = std::chrono::steady_clock;
    const auto begin = clock::now();
    options.progress = [&](const std::string& stage) {
        if (stage == "Validate") {
            // Snapshot before Feynman generation and all final validation work.
            // The OS high-water mark includes startup and loading the shared model inputs.
            const auto boundary = clock::now();
            const auto peak = highWaterRSS();
            std::ostringstream cutoff;
            cutoff << std::setprecision(12) << "Construction seconds "
                   << std::chrono::duration<double>(boundary - begin).count() << '\n';
            if (peak > 0) cutoff << "Construction peak RSS (bytes) " << peak << '\n';
            write_text(output / "before-validation.txt", cutoff.str());
        }
        notebook_output::print_stage(stage);
    };
    try {
        const auto& result = process.construct(options);
        const auto& construction = process.last_construction();
        const auto& checks = construction.validation;
        save_checks(output, checks);
        notebook_output::print_validation(checks);
        if (!checks.passed() || std::none_of(checks.numerical.begin(), checks.numerical.end(), [&](const auto& r) {
                return r.kind == "Feynman" && r.status == check_outcome::pass && !r.failures
                    && r.compared == options.validation.points;
            }))
            throw std::runtime_error("Incomplete signed Feynman validation");
        // The exact native representation suffices for subsequent simplification or export.
        write_text(output / "amplitude.expr", result.str() + "\n");
        std::ostringstream stats;
        stats << std::setprecision(12) << "Method " << method_name(construction.final_method)
              << "\nFirst method " << method_name(construction.first_method)
              << "\nSecond attempt " << construction.second_attempt_reason;
        // A very large factored amplitude can pass every check while its
        // expanded score is too costly to compute. Leave the numeric field
        // absent in this case so downstream comparisons see a missing score.
        try {
            const auto score = result.complexity();
            stats << "\nExpression complexity " << score;
        } catch (const std::length_error& e) {
            stats << "\nComplexity unavailable: " << e.what();
        } catch (const std::overflow_error& e) {
            stats << "\nComplexity unavailable: " << e.what();
        }
        stats << "\nExpression leaves " << result.leaf_count() << "\nTotal seconds " << construction.total_seconds << '\n';
        if (construction.final_method == reconstruction_method::sewing)
            stats << "Sewing route " << process.last_factorization().route
                  << "\nSewn block products " << construction.sewing_block_products
                  << "\nSewn elementary trees " << construction.sewing_elementary_trees << '\n';
        if (options.method != reconstruction_method::automatic && options.method != construction.final_method)
            throw std::logic_error("Forced constructor returned a different method");
        const auto peak_bytes = highWaterRSS();
        if (peak_bytes > 0) stats << "Process peak RSS (bytes) " << peak_bytes << '\n';
        for (const auto& [stage, seconds] : construction.seconds) stats << stage << '\t' << seconds << '\n';
        write_text(output / "construction.txt", stats.str());
        write_text(output / "status.tmp", "NATIVE_PASS\n");
        fs::rename(output / "status.tmp", output / "status");
        std::cout << stats.str() << "NATIVE_PASS" << std::endl;
    } catch (const construction_validation_error& e) {
        save_checks(output, e.report);
        const auto failed = [](const auto& r) { return r.status == check_outcome::fail; };
        const bool disagreement = std::any_of(e.report.checks.begin(), e.report.checks.end(), failed)
            || std::any_of(e.report.numerical.begin(), e.report.numerical.end(), failed);
        write_text(output / "status", disagreement ? "VALIDATION_FAIL\n" : "VALIDATION_UNRESOLVED\n");
        throw;
    } catch (const reconstruction_unresolved&) {
        write_text(output / "status", "CONSTRUCTION_UNRESOLVED\n");
        throw;
    }
    return 0;
} catch (const std::exception& e) {
    std::cerr << e.what() << std::endl;
    return 1;
}
