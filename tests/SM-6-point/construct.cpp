// From the HEPCAT root:
//   cmake -S tests/SM-6-point -B tests/results/build-sm-six -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=OFF
//   cmake --build tests/results/build-sm-six --target hepcat-sm-six-point --parallel 2
//   tests/results/build-sm-six/hepcat-sm-six-point . tests/results/sm-six-first 100000 861811 2 h h h h h h
// The last six arguments are all-incoming particle labels, including helicities for massless vectors.
// Each invocation needs a new output directory. NATIVE_PASS includes signed Feynman validation.

#include "hepcat.hpp"
#include "process_memory.hpp"
#include "../construction-progress.hpp"

#include <algorithm>
#include <charconv>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <string_view>

namespace fs = std::filesystem;
using namespace hepcat;

namespace {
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
    if (argc != 12)
        throw std::invalid_argument("Usage: hepcat-sm-six-point CHECKOUT NEW_OUTPUT POINTS SEED WORKERS leg1 leg2 leg3 leg4 leg5 leg6");
    const auto root = fs::canonical(argv[1]);
    const auto output = fs::absolute(argv[2]);
    construct_options options;
    options.validation.points = integer<std::size_t>(argv[3]);
    options.validation.seed = integer<std::uint64_t>(argv[4]);
    options.workers = integer<std::size_t>(argv[5]);
    if (!options.workers || options.validation.points < 10000)
        throw std::invalid_argument("Specify at least one worker and at least 10000 validation points");
    options.progress = notebook_output::print_stage;
    const std::vector<std::string> legs(argv + 6, argv + 12);
    if (!fs::create_directories(output))
        throw std::runtime_error("Output already exists: " + output.string());
    write_text(output / "status", "INCOMPLETE\n");
    std::ostringstream inputs;
    inputs << "All-incoming legs";
    for (const auto& leg : legs) inputs << ' ' << leg;
    inputs << "\nCheckout " << root << "\nVertex model 1, factorization model 2, validation model tests/reference-models/calchep/1"
           << "\nSeed " << *options.validation.seed << "\nPoints " << options.validation.points
           << "\nWorkers " << options.workers << '\n';
    write_text(output / "inputs.txt", inputs.str());
    std::cout << inputs.str() << "Output " << output << std::endl;

    model vertices(root / "models", 1, "SM"), cuts(root / "models", 2, "SM");
    amplitude process(legs, vertices, cuts);
    process.set_feynman_model(model(root / "tests/reference-models/calchep", 1, "Feynman"));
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
        stats << "Method " << (construction.final_method == reconstruction_method::ordered ? "ordered" : "ordinary")
              << "\nExpression leaves " << result.leaf_count() << "\nTotal seconds " << construction.total_seconds << '\n';
        const auto peak_bytes = highWaterRSS();
        if (peak_bytes > 0) stats << "Process peak RSS (bytes) " << peak_bytes << '\n';
        for (const auto& [stage, seconds] : construction.seconds) stats << stage << '\t' << seconds << '\n';
        write_text(output / "construction.txt", stats.str());
        write_text(output / "status.tmp", "NATIVE_PASS\n");
        fs::rename(output / "status.tmp", output / "status");
        std::cout << stats.str() << "NATIVE_PASS" << std::endl;
    } catch (const construction_validation_error& e) {
        save_checks(output, e.report);
        throw;
    }
    return 0;
} catch (const std::exception& e) {
    std::cerr << e.what() << std::endl;
    return 1;
}
