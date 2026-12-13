// From the HEPCAT root:
//   cmake -S tests/SM-6-point -B tests/results/build-sm-six -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=OFF
//   cmake --build tests/results/build-sm-six --target hepcat-sm-six-point --parallel 2
//   tests/results/build-sm-six/hepcat-sm-six-point . tests/results/sm-six-first 100000 861811 2 h h h h h h
// The last six arguments are all-incoming particle labels, including helicities for massless vectors.
// Each invocation needs a new output directory. NATIVE_PASS includes signed Feynman validation.
// For a paired 4-, 5- or 6-point benchmark, insert --method ordinary or
// --method sewing before the all-incoming legs and use a fresh process per method.
// --sewing-model DIR selects the pair from hepcat-write-sewing-model and checks
// residues with model 2 when available. --sewing-only DIR omits the catalog.
// --method diagrams uses the ordinary SM inputs. RESIDUES_SKIPPED marks any
// result lacking complete residue coverage and is distinct from NATIVE_PASS.
// For six-point sewing with restricted inputs, use --method direct --seeds DIRECTORY.
// Optional stages following DIRECTORY are --freeze-only, --screen-frozen SOURCE or
// --audit-frozen SOURCE. Every invocation writes a new output directory.

#include "hepcat.hpp"
#include "sewing_model.hpp"
#include "process_memory.hpp"
#include "residue.hpp"
#include "direct-sewing.hpp"
#include "runner-output.hpp"

#include <algorithm>
#include <charconv>
#include <chrono>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string_view>

namespace fs = std::filesystem;
using namespace hepcat;
using sm_six::write_text;
using sm_six::save_checks;

namespace {
constexpr auto usage =
    "hepcat-sm-six-point CHECKOUT NEW_OUTPUT POINTS SEED WORKERS\n"
    "  [--method auto|ordinary|ordered|sewing|diagrams] [--sewing-model DIR | --sewing-only DIR] LEG...\n"
    "  --sewing-model reads a generated sewing pair and checks residues with model 2 if available.\n"
    "  --sewing-only omits the lower-amplitude catalog. Skipped checks are reported.\n"
    "  --method diagrams uses the ordinary SM models.\n"
    "  --method direct --seeds DIR runs the separate restricted-input experiment.\n";

const char* method_name(reconstruction_method method) {
    switch (method) {
        case reconstruction_method::automatic: return "auto";
        case reconstruction_method::ordinary: return "ordinary";
        case reconstruction_method::ordered: return "ordered";
        case reconstruction_method::sewing: return "sewing";
    }
    throw std::logic_error("Unknown reconstruction method");
}

template<class T> T integer(std::string_view text) {
    T value{};
    const auto end = text.data() + text.size();
    const auto parsed = std::from_chars(text.data(), end, value);
    if (parsed.ec != std::errc{} || parsed.ptr != end)
        throw std::invalid_argument("Invalid unsigned integer: " + std::string(text));
    return value;
}


}

int main(int argc, char** argv) try {
    if (argc == 2 && std::string_view(argv[1]) == "--help") {
        std::cout << usage;
        return 0;
    }
    if (argc < 10) throw std::invalid_argument(usage);
    const auto root = fs::canonical(argv[1]);
    const auto output = fs::absolute(argv[2]);
    construct_options options;
    options.validation.points = integer<std::size_t>(argv[3]);
    options.validation.seed = integer<std::uint64_t>(argv[4]);
    options.workers = integer<std::size_t>(argv[5]);
    if (!options.workers || options.validation.points < 10000)
        throw std::invalid_argument("Specify at least one worker and at least 10000 validation points");
    if (std::string_view(argv[6]) == "--method" && std::string_view(argv[7]) == "direct")
        return sm_six::run_direct(root, output, options, argc-8, argv+8);
    fs::path sewing_dir;
    bool sewing_only = false, method_given = false;
    int first_leg = 6;
    while (first_leg < argc && std::string_view(argv[first_leg]).substr(0,2) == "--") {
        const std::string_view flag(argv[first_leg]);
        if (first_leg+1 == argc || !*argv[first_leg+1]) throw std::invalid_argument(usage);
        if (flag == "--method" && !method_given) {
            options.method = notebook_output::method_option(argv[first_leg+1]);
            method_given = true;
        } else if ((flag == "--sewing-model" || flag == "--sewing-only") && sewing_dir.empty()) {
            sewing_dir = argv[first_leg+1];
            sewing_only = flag == "--sewing-only";
        } else {
            throw std::invalid_argument(usage);
        }
        first_leg += 2;
    }
    const bool sew = !sewing_dir.empty() && (options.method == reconstruction_method::automatic ||
                                             options.method == reconstruction_method::sewing);
    if (sewing_only && !sew)
        throw std::invalid_argument("The requested method needs the ordinary models. Omit --sewing-only.");
    const std::vector<std::string> legs(argv + first_leg, argv + argc);
    if (legs.size() < 4 || legs.size() > 6)
        throw std::invalid_argument("Specify four, five or six all-incoming particle labels");
    if (!fs::create_directories(output))
        throw std::runtime_error("Output already exists: " + output.string());
    write_text(output / "status", "INCOMPLETE\n");
    std::ostringstream inputs;
    inputs << "All-incoming legs";
    for (const auto& leg : legs) inputs << ' ' << leg;
    inputs << "\nCheckout " << root;
    std::optional<model> cuts;
    if (!sew || (!sewing_only && fs::exists(root/"models/amps2.mdl")))
        cuts.emplace(root/"models", 2, "SM", std::max<std::size_t>(4,legs.size()-1));
    const bool matched = sew || (cuts && cuts->has_sewing_flags() &&
        (options.method == reconstruction_method::automatic || options.method == reconstruction_method::sewing));
    if (matched) {
        if (sew) inputs << "\nSewing inputs from " << sewing_dir;
        else inputs << "\nSewing with the three-point interactions and flagged model 2 amplitudes";
        if (cuts) inputs << "\nPhysical residue checks against model 2";
        else inputs << "\nNo lower-amplitude catalog loaded. Unavailable residue checks will be marked SKIPPED.";
        inputs << "\nValidation model tests/reference-models/calchep/1";
    } else {
        inputs << "\nVertex model 1, factorization model 2, validation model tests/reference-models/calchep/1";
    }
    inputs << "\nSeed " << *options.validation.seed << "\nPoints " << options.validation.points
           << "\nWorkers " << options.workers << "\nRequested method " << method_name(options.method) << '\n';
    write_text(output / "inputs.txt", inputs.str());
    std::cout << inputs.str() << "Output " << output << std::endl;

    const model vertices(sew ? sewing_dir : root/"models", 1, "SM");
    auto process = [&] {
        if (!sew) return amplitude(legs, vertices, cuts.value());
        const model four(sewing_dir, 2, "SM");
        if (!vertices.is_sewing_cubic() || !four.is_sewing_four_point())
            throw std::invalid_argument("Use the pair generated by hepcat-write-sewing-model.");
        return amplitude(legs, make_sewing_model(vertices, four), cuts);
    }();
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
        const bool limited = matched && !checks.skipped_residues.empty();
        if (!(limited ? checks.passed_available() : checks.passed()) ||
            std::none_of(checks.numerical.begin(), checks.numerical.end(), [&](const auto& r) {
                return r.kind == "Feynman" && r.status == check_outcome::pass && !r.failures
                    && r.compared == options.validation.points;
            }))
            throw std::runtime_error("Incomplete signed Feynman validation");
        // Preserve the shared graph for direct sewing. Expanding repeated
        // subexpressions as a string can exhaust memory on six vector legs.
        if (matched) {
            Algebra arena;
            const auto graph = validation_detail::import_expression(arena, result);
            std::ofstream out(output/"amplitude.expr");
            out.exceptions(std::ios::badbit | std::ios::failbit);
            sm_catalog::write_expression(out, arena, {legs, sm_six::ordered_masses(vertices, legs), graph});
            out.close();
        } else {
            write_text(output / "amplitude.expr", result.str() + "\n");
        }
        std::ostringstream stats;
        stats << std::setprecision(12) << "Method " << method_name(construction.final_method)
              << "\nFirst method " << method_name(construction.first_method)
              << "\nSecond attempt " << construction.second_attempt_reason;
        // A very large factored amplitude can pass every check while its
        // expanded score is too costly to compute. Leave the numeric field
        // absent in this case so downstream comparisons see a missing score.
        try {
            if (matched && result.leaf_count() > 100000) {
                stats << "\nExpression complexity deferred";
            } else {
                const auto score = result.complexity();
                stats << "\nExpression complexity " << score;
            }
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
        const std::string status = limited ? "RESIDUES_SKIPPED" : "NATIVE_PASS";
        write_text(output / "status.tmp", status + "\n");
        fs::rename(output / "status.tmp", output / "status");
        std::cout << stats.str() << status << std::endl;
        if (limited && cuts) return 1;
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
