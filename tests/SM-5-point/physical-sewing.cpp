// From the checkout, link against the same HEPCAT build as the external validator.
//   cmake -S tests/SM-6-point -B tests/results/sm-build -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=OFF
//   cmake --build tests/results/sm-build --target hepcat_reduce
//   c++ -O3 -std=c++17 -Icsource tests/SM-5-point/physical-sewing.cpp \
//       tests/results/sm-build/native/libhepcat_reduce.a -lgmpxx -lgmp -pthread -o tests/results/physical
//   tests/results/physical . tests/results/h5 100000 621901 1 --method direct --seeds SEED_DIR h h h h h
// Replace SEED_DIR with the output directory from SM-6-point/sewing_seeds.py.
// Supply five or six all-incoming legs. To separate construction from validation,
// insert --freeze-only or --audit-frozen SOURCE immediately before the legs.

#include "hepcat.hpp"
#include "../SM-6-point/direct-sewing.hpp"

#include <algorithm>
#include <charconv>
#include <iostream>
#include <sstream>

namespace fs = std::filesystem;
using namespace hepcat;
using sm_six::direct_status;
using sm_six::write_text;

namespace {
template<class T> T integer(std::string_view text) {
    T value{};
    const auto end = text.data() + text.size();
    const auto parsed = std::from_chars(text.data(), end, value);
    if (parsed.ec != std::errc{} || parsed.ptr != end)
        throw std::invalid_argument("Invalid unsigned integer " + std::string(text));
    return value;
}

sm_six::direct_options arguments(int argc, char** argv) {
    if (argc < 15 || std::string_view(argv[6]) != "--method" ||
        std::string_view(argv[7]) != "direct" || std::string_view(argv[8]) != "--seeds")
        throw std::invalid_argument("Expected CHECKOUT NEW_OUTPUT 100000 SEED WORKERS --method direct "
                                    "--seeds DIR [--freeze-only | --audit-frozen SOURCE] LEG...");
    sm_six::direct_options run;
    run.seeds = fs::canonical(argv[9]);
    int first = 10;
    if (std::string_view(argv[first]) == "--freeze-only") {
        run.freeze_only = true;
        ++first;
    } else if (std::string_view(argv[first]) == "--audit-frozen") {
        run.source = fs::canonical(argv[first + 1]);
        first += 2;
        if (sm_six::file_text(run.source / "status") != "DIRECT_FROZEN\n")
            throw std::invalid_argument("Expected a completed physical-only freeze");
    }
    if (argc - first != 5 && argc - first != 6)
        throw std::invalid_argument("Expected five or six all-incoming legs");
    run.legs.assign(argv + first, argv + argc);
    return run;
}

int check(const fs::path& root, const fs::path& output, const sm_six::direct_options& run,
          const model& cubics, const validation_options& options) {
    // All tests, even in a single combined invocation, operate on the saved graph.
    // Never import the existing amplitude for the multiplicity being constructed.
    const auto result = sm_six::read_direct(output, run.legs, sm_six::ordered_masses(cubics, run.legs));
    const auto max_lower = run.legs.size() - 1;
    const model lower(root / "models", 2, "SM", max_lower);
    const auto extra = lower.nonphysical_denominators(run.legs, result);
    std::ostringstream poles;
    poles << "Nonphysical denominators " << extra.size() << "\nLower multiplicity through " << max_lower
          << "\nExpression leaves " << result.leaf_count() << '\n';
    // Scoring expands products. Keep that optional diagnostic off the critical
    // path for large graphs, for which even counting monomials may exhaust RAM.
    if (result.leaf_count() <= 100000) {
        try {
            const auto score = result.complexity();
            poles << "Expression complexity " << score << '\n';
        } catch (const std::length_error& e) {
            poles << "Expression complexity unavailable: " << e.what() << '\n';
        }
    } else {
        poles << "Expression complexity deferred\n";
    }
    for (const auto& factor : extra) poles << factor << '\n';
    write_text(output / "physical-poles.txt", poles.str());
    std::cout << poles.str() << std::flush;
    if (!extra.empty()) {
        direct_status(output, "NONPHYSICAL_POLES", poles.str());
        return 1;
    }
    if (run.freeze_only) {
        direct_status(output, "DIRECT_FROZEN", "DIRECT_FROZEN\nCompletion applied no");
        return 0;
    }

    amplitude audit(run.legs, cubics, lower);
    audit.set_feynman_model(model(root / "tests/reference-models/calchep", 1, "Feynman"));
    const auto report = audit.validate(result, options);
    sm_six::save_checks(output, report);
    bool signed_pass = false, signed_fail = false, residue_fail = false, other_fail = false;
    for (const auto& row : report.numerical) {
        if (row.kind != "Feynman") continue;
        signed_fail = row.status == check_outcome::fail;
        signed_pass = row.status == check_outcome::pass && row.compared == options.points && !row.failures;
    }
    std::set<std::string> passed_checks;
    for (const auto& row : report.checks) {
        if (row.status == check_outcome::pass) passed_checks.insert(row.kind);
        if (row.status != check_outcome::fail) continue;
        if (row.kind == "Physical") residue_fail = true;
        else other_fail = true;
    }
    const bool passed = report.passed() && signed_pass && passed_checks.count("Physical") &&
                        passed_checks.count("HighEnergy") && passed_checks.count("Spurious") &&
                        passed_checks.count("Reference");
    const bool failed = residue_fail || other_fail || std::any_of(report.numerical.begin(), report.numerical.end(),
        [](const auto& row) { return row.status == check_outcome::fail; });
    const std::string status = passed ? "NATIVE_PASS" : failed ? "VALIDATION_FAIL" : "VALIDATION_UNRESOLVED";
    std::ostringstream summary;
    summary << status << "\nCompletion applied no\nPhysical residue mismatch " << residue_fail
            << "\nOther intrinsic mismatch " << other_fail << "\nSigned Feynman mismatch " << signed_fail
            << "\nSigned Feynman passed " << signed_pass;
    direct_status(output, status, summary.str());
    std::cout << summary.str() << std::endl;
    return passed ? 0 : 1;
}
} // namespace

int main(int argc, char** argv) try {
    const auto run = arguments(argc, argv);
    const auto root = fs::canonical(argv[1]);
    const auto output = fs::absolute(argv[2]);
    validation_options options;
    options.points = integer<std::size_t>(argv[3]);
    options.seed = integer<std::uint64_t>(argv[4]);
    options.workers = integer<std::size_t>(argv[5]);
    if (options.points != 100000 || !options.workers)
        throw std::invalid_argument("Expected 100000 points and at least one worker");
    if (!fs::create_directories(output))
        throw std::runtime_error("Output already exists " + output.string());
    std::string stage = "Read restricted models";
    direct_status(output, "INCOMPLETE", stage);
    try {
        std::ostringstream inputs;
        inputs << "All-incoming legs";
        for (const auto& leg : run.legs) inputs << ' ' << leg;
        inputs << "\nCheckout " << root << "\nRestricted sewing seeds " << run.seeds
               << "\nSeed " << *options.seed << "\nPoints " << options.points << "\nWorkers " << options.workers
               << "\nRequested method direct\nPole requirement AllPhysical\n";
        if (!run.source.empty()) inputs << "Frozen source " << run.source << '\n';
        write_text(output / "inputs.txt", inputs.str());
        std::cout << inputs.str() << std::flush;
        const model cubics(run.seeds, 1, "SM");
        sm_six::verify_multiplicity(cubics, 3, 71);
        if (run.source.empty()) {
            stage = "Sew from restricted inputs";
            sm_six::freeze_direct(output, run, cubics);
        } else {
            stage = "Check frozen provenance";
            sm_six::reuse_direct(run.source, output, run.seeds, false);
        }
        stage = "Check frozen graph";
        return check(root, output, run, cubics, options);
    } catch (const reconstruction_unresolved& e) {
        direct_status(output, stage == "Sew from restricted inputs" ? "CONSTRUCTION_UNRESOLVED"
                                                                   : "VALIDATION_UNRESOLVED",
                      stage + "\n" + e.what());
        throw;
    } catch (const std::exception& e) {
        direct_status(output, "ERROR", stage + "\n" + e.what());
        throw;
    }
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 2;
}
