// Full QED catalog runner for regressions and paper reproduction.
// Start with examples/QED-construction.cpp for a worked example.
// From the HEPCAT repository root:
//   cmake -S csource -B tests/results/native-reduce-build -DCMAKE_BUILD_TYPE=Release
//   cmake --build tests/results/native-reduce-build --target hepcat-qed --parallel
//   tests/results/native-reduce-build/hepcat-qed --family eeAA --preference physical
// The example above constructs all four photon helicities and runs the CalcHEP
// and MadGraph checks at 100,000 phase-space points by default. To run the entire
// catalog through nine points, use --publication. Ten-point construction is available with --legs 10.
// To validate an existing catalog entry directly, add --retrieve.
// Use --list to see families and --help for installation paths and other options.
// Each run prints its directory under tests/results/spinas-output. Open construction.tsv
// for scores and, inside each pole preference and family, checks.txt for validations
// and the .txt amplitudes in spinor notation. Use .tex for papers, .wl with
// Mathematica HEPCAT, and .expr to reload the exact native expression.
// The threshold applies to the full elementary expression. When a permutation
// sum is displayed, summand_complexity scores the expression inside that sum.
// For a method comparison, pass --method ordinary or --method ordered. Use
// --legs N --lower-models DIR to supply models 4 and 5 containing only rows
// below N legs. The full catalog and Feynman rules then enter the signed tests
// after construction. To measure per-case peak memory, run one helicity per
// invocation. Peak bytes are whole-process high-water readings.
//
// To extend the notebook, start at the process list below. construct_helicity()
// shows how to set up, construct, check, and save one amplitude. construct_family()
// collects the checked helicities for the numerical export.

#include "hepcat.hpp"
#include "construction-progress.hpp"
#include "process_memory.hpp"
#include <algorithm>
#include <chrono>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <tuple>

namespace fs = std::filesystem;
using namespace hepcat;
namespace {

struct helicity_case {
    std::string helicities;         // One sign for each photon, in all-incoming order.
    std::size_t physical = 0, spurious = 0; // Zero means no pre-existing score target.
};

struct family {
    std::string name;
    std::vector<std::string> fermions; // Ordered external fermions. The photons follow them.
    std::vector<helicity_case> examples;
};

// A measured size can guard a new prediction even when its only signed
// reference is the independent Feynman model. The constructor never sees it.
helicity_case prediction(std::string helicities, std::size_t physical = 0, std::size_t spurious = 0) {
    return {std::move(helicities), physical, spurious};
}

// Add a family or helicity here. For example, {"++-", 62, 63} measures three
// photons against the physical and spurious complexity targets, respectively.
// An empty helicity string is a purely massive process. Supply its signed
// reference in the corresponding model. Photon permutations cover labeled helicities.
const std::vector<family> notebook = {
    // Four external particles
    {"eeAA", {"e", "E"}, {{"++", 1, 1}, {"+-", 10, 10}, {"-+", 10, 10}, {"--", 1, 1}}},
    {"eeee", {"e", "E", "E", "e"}, {{"", 8, 8}}},

    // Five external particles
    {"eeAAA", {"e", "E"}, {{"+++", 27, 30}, {"++-", 62, 63}, {"+--", 62, 63}, {"---", 27, 30}}},
    {"eeeeA", {"e", "E", "E", "e"}, {{"+", 160, 160}, {"-", 160, 160}}},

    // Six external particles
    {"eeAAAA",
     {"e", "E"},
     {{"++++", 108, 120},
      {"+++-", 327, 416},
      {"++--", 692, 712},
      {"+---", 327, 416},
      {"----", 108, 120}}},
    {"eeeeAA", {"e", "E", "E", "e"}, {{"++", 1200, 1216}, {"+-", 1600, 1632}, {"--", 1200, 1216}}},
    {"eeeeee", {"e", "E", "e", "E", "e", "E"}, {{"", 3168, 3168}}},

    // Seven external particles. One representative for each number of negative
    // photons covers all assignments under permutations of identical photons.
    {"eeAAAAA", {"e", "E"},
     {{"+++++", 820, 920},
      prediction("++++-", 3966, 4634), prediction("+++--", 7683, 12672),
      prediction("++---", 7683, 12672), prediction("+----", 3966, 4634),
      prediction("-----", 820, 920)}},
    {"eeeeAAA", {"e", "E", "E", "e"},
     {prediction("+++", 33792, 25792), prediction("++-", 41280, 27648),
      prediction("+--", 41280, 27648), prediction("---", 33792, 25792)}},
    {"eeeeeeA", {"e", "E", "e", "E", "e", "E"},
     {prediction("+", 85248, 85248), prediction("-", 85248, 85248)}},

    // Eight external particles. Measured targets guard the expanded expressions.
    // The validation report scores the shorter permutation summands separately.
    {"eeAAAAAA", {"e", "E"}, {{"++++++", 16515, 16530},
                              prediction("+++++-", 59110, 69988), prediction("++++--", 137062, 199628),
                              prediction("+++---", 266940, 368928), prediction("++----"),
                              prediction("+-----"), prediction("------")}},
    {"eeeeAAAA", {"e", "E", "E", "e"},
     {prediction("++++", 1006800, 664368), prediction("+++-", 1032384, 589056),
      prediction("++--", 1062768, 598704), prediction("+---"), prediction("----")}},
    {"eeeeeeAA", {"e", "E", "e", "E", "e", "E"},
     {prediction("++", 2020032, 2009376), prediction("+-", 2233728, 1908576), prediction("--")}},
    {"eeeeeeee", {"e", "E", "e", "E", "e", "E", "e", "E"}, {prediction("", 2433024, 2433024)}},

    // Nine external particles, one ordered representative per helicity count.
    {"eeAAAAAAA", {"e", "E"},
     {prediction("+++++++"), prediction("++++++-"), prediction("+++++--"), prediction("++++---"),
      prediction("+++----"), prediction("++-----"), prediction("+------"), prediction("-------")}},
    {"eeeeAAAAA", {"e", "E", "E", "e"},
     {prediction("+++++"), prediction("++++-"), prediction("+++--"), prediction("++---"),
      prediction("+----"), prediction("-----")}},
    {"eeeeeeAAA", {"e", "E", "e", "E", "e", "E"},
     {prediction("+++"), prediction("++-"), prediction("+--"), prediction("---")}},
    {"eeeeeeeeA", {"e", "E", "e", "E", "e", "E", "e", "E"}, {prediction("+"), prediction("-")}},

    // Ten-point predictions use the ordinary model constructor. The sector
    // polynomials in QED-10-point are independent of this calculation.
    {"eeAAAAAAAA", {"e", "E"},
     {prediction("++++++++"), prediction("+++++++-"), prediction("++++++--"),
      prediction("+++++---"), prediction("++++----"), prediction("+++-----"),
      prediction("++------"), prediction("+-------"), prediction("--------")}},
    {"eeeeAAAAAA", {"e", "E", "E", "e"},
     {prediction("++++++"), prediction("+++++-"), prediction("++++--"), prediction("+++---"),
      prediction("++----"), prediction("+-----"), prediction("------")}},
    {"eeeeeeAAAA", {"e", "E", "e", "E", "e", "E"},
     {prediction("++++"), prediction("+++-"), prediction("++--"), prediction("+---"), prediction("----")}},
    {"eeeeeeeeAA", {"e", "E", "e", "E", "e", "E", "e", "E"},
     {prediction("++"), prediction("+-"), prediction("--")}},
    {"eeeeeeeeee", {"e", "E", "e", "E", "e", "E", "e", "E", "e", "E"}, {prediction("")}},
};

struct settings {
    fs::path root = fs::current_path(), output, spinas;
    fs::path lower_models;
    reconstruction_method method = reconstruction_method::automatic;
    external_options engines;
    std::string family_filter, preference = "both", helicity_filter;
    bool publication = false, list = false, construct_only = false, retrieve = false;
    std::optional<unsigned> legs;
    std::size_t workers = 0;
    std::uint64_t seed = std::chrono::high_resolution_clock::now().time_since_epoch().count();
};

std::ofstream file(const fs::path& path);
void print_checks(std::ostream& out, const validation_report& report);
std::string clean_cell(std::string text);

struct construction_models {
    const model& vertices;
    const model& factorization;
    const model& feynman;
    const model& catalog;
};

std::vector<std::string> external_legs(const family& process, const helicity_case& entry) {
    auto legs = process.fermions;
    for (char sign : entry.helicities) {
        if (sign != '+' && sign != '-')
            throw std::invalid_argument("Expected + or - in the photon helicities for " + process.name);
        legs.emplace_back(sign == '+' ? "A.+" : "A.-");
    }
    return legs;
}

template <class Measure>
std::optional<std::size_t> measure_score(Measure measure, std::ostream& log, const std::string& label) {
    try {
        return measure();
    } catch (const std::length_error& error) {
        log << label << " unavailable: " << error.what() << '\n';
    } catch (const std::overflow_error& error) {
        log << label << " unavailable: " << error.what() << '\n';
    }
    return std::nullopt;
}

spinas_component construct_helicity(const settings& run, const construction_models& models,
                                      const family& process, const helicity_case& entry, bool spurious,
                                      const fs::path& directory,
                                      std::ostream& log, std::ostream& scores) {
    const auto legs = external_legs(process, entry);
    const std::string policy = spurious ? "spurious" : "physical";
    const std::string branch = entry.helicities.empty() ? "massive" : entry.helicities;
    const auto relative_dir = directory.lexically_relative(run.output);

    // A four-point cut needs only cubic vertices. Higher-point cuts use the
    // lower-point amplitudes stored in the selected factorization model.
    const model& cuts = legs.size() == 4 && !models.factorization.has_sewing_flags()
                      ? models.vertices : models.factorization;
    const auto preference = spurious ? generation_references::cyclic : generation_references::physical;
    amplitude amp(legs, models.vertices, cuts, preference);
    const bool separate_benchmarks = !run.lower_models.empty();
    if (!separate_benchmarks) amp.set_feynman_model(models.feynman);
    construct_options options;
    options.workers = run.workers;
    options.method = run.method;
    options.pole_preference = preference;
    options.validation.seed = run.seed;
    options.validation.points = run.engines.points;
    options.validation.workers = run.workers;
    long long construction_peak = -1;
    options.progress = [&](const std::string& stage) {
        if (stage == "Validate") construction_peak = highWaterRSS();
        notebook_output::print_stage(stage);
    };
    if (run.lower_models.empty() && !run.retrieve && legs.size() <= 9)
        options.reference_amplitude = models.catalog.retrieve_amplitude(legs);

    const auto started = std::chrono::steady_clock::now();
    auto result = run.retrieve ? models.catalog.retrieve_amplitude(legs) : amp.construct(options);
    std::string method = "retrieved";
    double construction_seconds = 0;
    if (!run.retrieve) {
        const auto& report = amp.last_construction();
        method = (amp.last_factorization().route == "EqualHelicityDiracLine" ||
                  amp.last_factorization().route == "MixedHelicityDiracLine") ? "dirac-line" :
                 report.final_method == reconstruction_method::sewing ? "sewing" :
                 report.final_method == reconstruction_method::ordered ? "ordered" : "ordinary";
        for (const auto& [stage, seconds] : report.seconds)
            if (stage != "Validate") construction_seconds += seconds;
    }
    auto validation = run.retrieve ? amp.validate(result, options.validation) : amp.last_construction().validation;
    auto reference = options.reference_amplitude;
    if (separate_benchmarks) {
        amp.set_feynman_model(models.feynman).generate_feynman_diagrams(run.workers);
        if (legs.size() <= 9) reference = models.catalog.retrieve_amplitude(legs);
        validation = reference ? amp.validate_against(*reference, options.validation) : amp.validate(options.validation);
        if (!validation.passed()) throw construction_validation_error(validation);
    }
    const double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now()-started).count();
    const auto reference_score = reference ? measure_score([&]{return reference->complexity();},log,"model complexity")
                                           : std::nullopt;
    const auto baseline = spurious ? entry.spurious : entry.physical;
    auto target = reference_score;
    if (baseline) target = std::min(baseline, target.value_or(baseline));

    log << branch << (run.retrieve ? " retrieved from the model" : " constructed") << ", live checks\n";
    print_checks(log, validation);
    notebook_output::print_validation(validation);
    if (!validation.passed()) throw std::runtime_error("Amplitude validation failed");
    notebook_output::write_expression(directory / branch, result);

    const auto complexity = measure_score([&] { return result.complexity(); }, log, branch + " elementary complexity");
    const auto summand = measure_score([&] { return result.permutation_summand_complexity(); },
                                       log, branch + " summand complexity");
    const bool meets_target = !target || (complexity && *complexity <= *target);
    const auto measured = complexity ? std::to_string(*complexity) : "UNMEASURED";
    const char* score_status = meets_target ? "PASS" : "VALID_BUT_LONGER";
    if (!complexity)
        score_status = "VALID_SCORE_UNAVAILABLE";
    const auto leaves = result.leaf_count();
    if (!run.lower_models.empty()) {
        auto audit = file(directory / (branch + ".poles.tsv"));
        audit << "source\tdisplayed_nonphysical_denominator\n";
        for (const auto& pole : cuts.nonphysical_denominators(legs, result))
            audit << "constructed\t" << pole << '\n';
        if (reference)
            for (const auto& pole : cuts.nonphysical_denominators(legs, *reference))
                audit << "catalog\t" << pole << '\n';
    }
    scores << policy << '\t' << process.name << '\t' << branch << '\t' << score_status << '\t'
           << measured << '\t' << (target ? std::to_string(*target) : "") << '\t'
           << (reference_score ? std::to_string(*reference_score) : "") << '\t' << run.engines.points
           << '\t' << elapsed << "\t\t" << leaves << '\t'
           << (reference ? std::to_string(reference->leaf_count()) : "") << '\t'
           << (summand ? std::to_string(*summand) : "") << '\t' << method << '\t'
           << construction_seconds << '\t' << highWaterRSS() << '\t' << construction_peak << '\n'
           << std::flush;
    std::cout << "    Elementary complexity   " << measured;
    if (target) std::cout << " (target " << *target << ", " << (meets_target ? "met" : "unmet") << ')';
    std::cout << ", " << notebook_output::number(leaves) << " leaves\n";
    if (summand) std::cout << "    Permutation summand     " << *summand << " (weighted complexity)\n";
    std::cout << "    Time                    " << notebook_output::seconds(elapsed) << '\n'
              << "    Formula files           " << (relative_dir / (branch + ".txt")).string()
              << "  (also .tex, .wl and .expr)" << std::endl;

    return {legs, std::move(result)};

}

bool validate_export(const settings& run, const model& vertices, const family& process,
                     const std::vector<spinas_component>& components, const fs::path& directory,
                     std::ostream& log) {
    spinas_export_options write;
    write.name = process.name;
    write.spinas_directory = run.spinas;
    write.runtime_directory = run.engines.runtime_directory;
    auto backends = run.engines;
    backends.progress = notebook_output::print_stage;
    if (process.examples.size() == 1 && !process.examples.front().helicities.empty()) {
        // With one photon-helicity assignment we can compare its polarized
        // rate with MadGraph. CalcHEP needs every helicity for its spin sum.
        const auto& helicities = process.examples.front().helicities;
        backends.run_calchep = false;
        backends.calchep_directory.clear();
        backends.calchep_model_directory.clear();
        for (std::size_t i = 0; i < helicities.size(); ++i)
            write.fixed_helicities[process.fermions.size() + i] = helicities[i] == '+' ? 2 : -2;
        std::cout << "    SKIP CalcHEP polarization sum (only one photon-helicity assignment is available).\n";
    }
    notebook_output::print_stage("Writing the SPINAS process and external comparison programs");
    write.expected_spin_sums = backends.expected_spin_sums();
    auto project = write_spinas_process(directory / "spinas", vertices, components, write);
    write_external_project(project, vertices, backends);
    const auto external = validate_external_project(project, backends);

    if (backends.run_calchep)
        log << "CalcHEP summed report " << external.calchep_report << " exit=" << external.calchep
            << '\n';
    else
        log << "CalcHEP unpolarized comparison requires the full helicity family.\n";
    log << "MadGraph polarized and summed report " << external.madgraph_report
        << " exit=" << external.madgraph << '\n';
    return external.passed();
}

bool construct_family(const settings& run, const construction_models& models, const family& process,
                      bool spurious, std::ostream& scores) {
    const std::string policy = spurious ? "spurious" : "physical";
    const auto directory = run.output / policy / process.name;
    fs::create_directories(directory);
    auto log = file(directory / "checks.txt");

    std::vector<spinas_component> components;
    for (const auto& entry : process.examples) {
        const std::string branch = entry.helicities.empty() ? "massive" : entry.helicities;
        const auto legs = external_legs(process, entry);
        std::cout << "\n  ";
        if (entry.helicities.empty())
            std::cout << "Massive external particles";
        else
            std::cout << "Photon helicities " << entry.helicities;
        std::cout << "    (all incoming:";
        for (const auto& leg : legs)
            std::cout << ' ' << leg;
        std::cout << ")\n" << std::flush;
        try {
            auto selected = construct_helicity(run, models, process, entry, spurious,
                                               directory, log, scores);
            components.push_back(std::move(selected));
        } catch (const std::exception& error) {
            const auto baseline = spurious ? entry.spurious : entry.physical;
            scores << policy << '\t' << process.name << '\t' << branch << "\tUNRESOLVED\t\t" << baseline
                   << "\t\t\t\t" << clean_cell(error.what()) << "\t\t\t\t\t\t\t\n"
                   << std::flush;
            if (auto failure = dynamic_cast<const construction_validation_error*>(&error)) {
                print_checks(log, failure->report);
                notebook_output::print_validation(failure->report);
            }
            std::cerr << "    UNRESOLVED  " << branch << ": " << error.what() << "\n    See "
                      << (directory / "checks.txt").lexically_relative(run.output).string() << '\n';
        }
    }
    // The ordinary run reports correctness and expression size separately.
    const bool constructed = components.size() == process.examples.size();

    if (run.construct_only)
        return constructed;
    if (components.size() != process.examples.size()) {
        std::cerr << "    SKIP external validation. A required helicity could not be constructed.\n";
        return false;
    }
    std::cout << "\n  External validation\n" << std::flush;
    // Photon permutations preserve the number of negative helicities. Until
    // every such sector is available, export each known helicity separately.
    const auto photons = process.examples.front().helicities.size();
    std::set<std::size_t> sectors;
    for (const auto& entry : process.examples)
        sectors.insert(std::count(entry.helicities.begin(),entry.helicities.end(),'-'));
    bool external_passed = true;
    if (components.size()>1 && sectors.size()!=photons+1) {
        for (std::size_t i=0; i<components.size(); ++i) {
            const auto& entry=process.examples[i];
            const family polarized{process.name,process.fermions,{entry}};
            const auto destination=directory/entry.helicities;
            fs::create_directories(destination);
            external_passed &= validate_export(run,models.vertices,polarized,{components[i]},destination,log);
        }
    } else {
        external_passed = validate_export(run, models.vertices, process, components, directory, log);
    }
    return external_passed;
}

std::vector<family> selected_families(const settings& run) {
    std::vector<family> selected;
    for (auto process : notebook) {
        if (!run.family_filter.empty() && run.family_filter != process.name) continue;
        if (!run.list && !run.legs && run.family_filter.empty() &&
            process.fermions.size() + process.examples.front().helicities.size() > 9) continue;
        if (run.legs && process.fermions.size() + process.examples.front().helicities.size() != *run.legs)
            continue;
        auto& entries = process.examples;
        entries.erase(std::remove_if(entries.begin(), entries.end(), [&](const helicity_case& entry) {
            return ((run.publication || run.retrieve) && process.fermions.size() + entry.helicities.size() > 9) ||
                   (!run.helicity_filter.empty() && run.helicity_filter != entry.helicities);
        }), entries.end());
        if (!entries.empty()) selected.push_back(std::move(process));
    }
    if (selected.empty())
        throw std::invalid_argument("no QED amplitudes match the selected family, multiplicity and reference");
    return selected;
}

bool run_families(const settings& run) {
    notebook_output::print_stage("Reading the QED vertices and Feynman rules");
    const model vertices(run.root / "models", 3);
    const model feynman(run.engines.calchep_model_directory, 2);
    auto scores = file(run.output / "construction.tsv");
    scores << "preference\tfamily\thelicity\tstatus\tcpp_complexity\tthreshold\treference_complexity"
              "\tpoints\tseconds\tdetail\tcpp_leaves\treference_leaves\tsummand_complexity"
              "\tmethod\tconstruction_seconds\tprocess_peak_bytes\tconstruction_peak_bytes\n";

    const auto families = selected_families(run);
    std::size_t largest = 0;
    for (const auto& family : families)
        largest = std::max(largest, family.fermions.size() + family.examples.front().helicities.size());
    const auto total = families.size() * (run.preference == "both" ? 2 : 1);
    std::size_t number = 0, passed = 0;
    for (bool spurious : {false, true}) {
        const std::string policy = spurious ? "spurious" : "physical";
        if (run.preference != "both" && run.preference != policy)
            continue;
        const model catalog(run.root / "models", spurious ? 5 : 4, vertices.parameter_scope(), largest);
        const auto cuts = run.lower_models.empty() ? catalog :
            model(run.lower_models, spurious ? 5 : 4, vertices.parameter_scope());
        if (!run.lower_models.empty())
            for (const auto& row : cuts.vertices())
                if (row.legs.size() >= *run.legs)
                    throw std::invalid_argument("The lower-point model contains a target or higher-point entry");
        const construction_models models{vertices, cuts, feynman, catalog};
        for (const auto& process : families) {
            std::cout << "\n[" << ++number << '/' << total << "] " << process.name << "  |  "
                      << (spurious ? "AllSpurious" : "AllPhysical") << std::endl;
            try {
                const bool success =
                    construct_family(run, models, process, spurious, scores);
                passed += success;
                std::cout << "  " << (success ? "PASS" : "FAIL") << "  " << process.name << " ("
                          << policy << " poles)\n"
                          << std::flush;
            } catch (const std::exception& error) {
                std::cerr << "  FAIL  " << process.name << " (" << policy << " poles): " << error.what()
                          << '\n';
            }
        }
    }
    std::cout << "\nFamily runs passed    " << passed << '/' << total << "\n"
              << "Construction scores   construction.tsv\n";
    return passed == total;
}

// Save the outputs produced by this run.

// Model 4/5 contains one representative per photon permutation. Bind its slots
// in the requested order, preserving the order of identical external fermions.
std::ofstream file(const fs::path& path) {
    std::ofstream stream(path);
    stream.exceptions(std::ios::badbit | std::ios::failbit);
    return stream;
}

void print_checks(std::ostream& out, const validation_report& report) {
    for (const auto& row : report.checks)
        out << row.kind << ' ' << row.label << ' '
            << (row.status == check_outcome::pass   ? "PASS"
                : row.status == check_outcome::fail ? "FAIL"
                                                    : "UNRESOLVED")
            << ' ' << row.detail << '\n';
    for (const auto& row : report.numerical)
        out << row.kind << " points=" << row.compared << " failures=" << row.failures
            << " raw_max_relative=" << row.max_relative_error << " replays=" << row.replays
            << " replay_max_relative=" << row.max_replay_relative_error << " " << row.detail << '\n';
}
std::string clean_cell(std::string text) {
    for (char& c : text)
        if (c == '\n' || c == '\r' || c == '\t')
            c = ' ';
    return text;
}

unsigned long long integer_option(const std::string& value) {
    if (value.empty() || value.find_first_not_of("0123456789") != value.npos)
        throw std::invalid_argument("expected a nonnegative integer, got " + value);
    return std::stoull(value);
}

// Command-line selection and installation paths.

void usage() {
    std::cout << R"(HEPCAT QED amplitude construction

Usage
  hepcat-qed [options]
  hepcat-qed --family eeAA --preference physical
  hepcat-qed --family eeAAA --helicity ++- --construct-only
  hepcat-qed --legs 7 --construct-only
  hepcat-qed --legs 8 --workers 1
  hepcat-qed --family eeAAA --retrieve

Process selection
  --list                     Show the available families, helicities, and score targets.
  --legs N                   Select processes with N external particles (4 through 10).
  --family NAME              Run one family from the list.
  --helicity SIGNS           Select one entry with --family. Its external test uses polarized MadGraph.
  --preference MODE          physical, spurious, or both (default).
  --construct-only           Run the native construction and signed checks.
  --retrieve                 Read the amplitude from model 4 or 5 and validate it afresh.
  --method MODE              auto, diagrams (ordinary), ordered, or sewing.
  --lower-models DIR         With --legs, construct using separate lower-point model tables.
                             Compare to the target catalog only after construction.
  --publication              Select the catalog through nine points.

Sampling and files
  --points N                 Phase-space points per comparison (default 100,000, minimum 10,000).
  --seed N                   Repeat a run with the same random seed.
  --workers N                Number of construction and validation workers.
  --root DIR                 HEPCAT checkout (default is the working directory).
  --output DIR               Place this run's directory under DIR.

External programs
  --spinas DIR               SPINAS checkout.
  --calchep DIR              CalcHEP installation.
  --madgraph DIR             MadGraph installation.
  --python EXE               Python interpreter for MadGraph (default from the launcher).
  --cmake EXE                CMake executable.

The all-positive conjecture and precision study is available in hepcat-qed-formulas.
)";
}

void list(const settings& run) {
    std::cout << "QED notebook inventory\n\n"
              << std::left << std::setw(11) << "Family" << std::setw(18) << "Photon helicities"
              << std::right << std::setw(11) << "AllPhysical" << std::setw(14) << "AllSpurious" << '\n';
    for (const auto& process : selected_families(run)) {
        bool first = true;
        for (const auto& entry : process.examples) {
            const auto helicities = entry.helicities.empty() ? "(no photons)" : entry.helicities;
            std::cout << std::left << std::setw(11) << (first ? process.name : "") << std::setw(18)
                      << helicities << std::right << std::setw(11)
                      << (entry.physical ? std::to_string(entry.physical) : "-") << std::setw(14)
                      << (entry.spurious ? std::to_string(entry.spurious) : "-") << '\n';
            first = false;
        }
    }
    std::cout << "\nThe score columns give weighted complexity targets. A dash marks a new calculation.\n"
              << "The separate all-positive formula study covers 2 through 8 photons.\n";
}

settings options(int argc, char** argv) {
    settings s;
    bool explicit_python = false, explicit_seed = false, explicit_points = false;
    for (int i = 1; i < argc; ++i) {
        std::string key = argv[i];
        if (key == "--help") {
            usage();
            std::exit(0);
        }
        if (key == "--publication") {
            s.publication = true;
            continue;
        }
        if (key == "--list") {
            s.list = true;
            continue;
        }
        if (key == "--retrieve") { s.retrieve = true; continue; }
        if (key == "--construct-only") {
            s.construct_only = true;
            continue;
        }
        if (key == "--skip-formulas") continue; // Compatibility with earlier construction commands.
        if (++i == argc)
            throw std::invalid_argument("missing argument for " + key);
        std::string v = argv[i];
        if (key == "--root")
            s.root = v;
        else if (key == "--output")
            s.output = v;
        else if (key == "--workers")
            s.workers = integer_option(v);
        else if (key == "--legs") {
            auto n = integer_option(v);
            if (n < 4 || n > 10) throw std::invalid_argument("--legs must be 4 through 10");
            s.legs = static_cast<unsigned>(n);
        }
        else if (key == "--points") {
            s.engines.points = integer_option(v);
            explicit_points = true;
        } else if (key == "--seed") {
            s.seed = integer_option(v);
            explicit_seed = true;
        } else if (key == "--family")
            s.family_filter = v;
        else if (key == "--helicity")
            s.helicity_filter = v;
        else if (key == "--preference")
            s.preference = v;
        else if (key == "--lower-models")
            s.lower_models = fs::absolute(v);
        else if (key == "--method") {
            if (v == "ordered") s.method = reconstruction_method::ordered;
            else if (v == "ordinary" || v == "diagrams") s.method = reconstruction_method::ordinary;
            else if (v == "sewing") s.method = reconstruction_method::sewing;
            else if (v == "auto") s.method = reconstruction_method::automatic;
            else throw std::invalid_argument("method must be auto, diagrams (ordinary), ordered, or sewing");
        }
        else if (key == "--spinas")
            s.spinas = v;
        else if (key == "--madgraph")
            s.engines.madgraph_directory = v;
        else if (key == "--calchep")
            s.engines.calchep_directory = v;
        else if (key == "--python") {
            s.engines.python_executable = v;
            explicit_python = true;
        } else if (key == "--cmake")
            s.engines.cmake_executable = v;
        else
            throw std::invalid_argument("unknown option " + key);
    }
    if (!explicit_points)
        s.engines.points = 100000;
    if (s.publication) {
        if (!explicit_seed)
            s.seed = 861811;
        if (s.engines.points < 100000)
            throw std::invalid_argument("--publication requires at least 100000 comparison points");
    }
    if (s.preference != "physical" && s.preference != "spurious" && s.preference != "both")
        throw std::invalid_argument("pole preference must be physical, spurious or both");
    if (s.engines.points < 10000)
        throw std::invalid_argument("at least 10000 comparison points are required");
    if (!s.lower_models.empty() && (!s.legs || s.retrieve))
        throw std::invalid_argument("--lower-models requires --legs and construction");
    if (s.retrieve && s.method != reconstruction_method::automatic)
        throw std::invalid_argument("--method selects a constructor and cannot be combined with --retrieve");
    if (!s.family_filter.empty() &&
        std::none_of(notebook.begin(), notebook.end(),
                     [&](const family& f) { return f.name == s.family_filter; }))
        throw std::invalid_argument("unknown notebook family " + s.family_filter);
    if (!s.helicity_filter.empty()) {
        if (s.family_filter.empty())
            throw std::invalid_argument("--helicity requires --family");
        for (auto& f : notebook)
            if (f.name == s.family_filter &&
                std::none_of(f.examples.begin(), f.examples.end(),
                             [&](auto& e) { return e.helicities == s.helicity_filter; }))
                throw std::invalid_argument("helicity is not a notebook cell for " + f.name);
    }
    s.root = fs::weakly_canonical(fs::absolute(s.root));
    if (s.output.empty())
        s.output = s.root / "tests/results/spinas-output";
    s.output = fs::absolute(s.output).lexically_normal();
    auto sibling = s.root.parent_path();
    if (s.spinas.empty())
        s.spinas = sibling / "spinas";
    if (s.engines.calchep_directory.empty())
        s.engines.calchep_directory = sibling / "CalcHEP/calchep_3.9.2";
    if (s.engines.madgraph_directory.empty())
        s.engines.madgraph_directory = sibling / "MadGraph";
    s.spinas = fs::absolute(s.spinas);
    s.engines.calchep_directory = fs::absolute(s.engines.calchep_directory);
    s.engines.madgraph_directory = fs::absolute(s.engines.madgraph_directory);
    if (!explicit_python && !s.construct_only && !s.list) {
        std::ifstream launcher(s.engines.madgraph_directory / "bin/mg5_aMC");
        std::string line;
        if (std::getline(launcher, line) && line.rfind("#!/", 0) == 0) {
            std::string interpreter = line.substr(2);
            if (fs::path(interpreter).filename().string().rfind("python", 0) == 0 &&
                fs::is_regular_file(interpreter))
                s.engines.python_executable = interpreter;
        }
    }
    s.engines.runtime_directory = s.root / "source/internal/export";
    s.engines.calchep_model_directory = s.root / "tests/reference-models/calchep";
    s.engines.calchep_model_number = 2;
    s.engines.madgraph_model = "sm-full";
    s.engines.allowed_pdgs = {11, 22};
    s.engines.seed = s.seed;
    s.engines.workers = s.workers;
    return s;
}

} // namespace

int main(int argc, char** argv) {
    try {
        auto run = options(argc, argv);
        if (run.list) {
            list(run);
            return 0;
        }
        if (!fs::is_regular_file(run.root / "models/amps3.mdl"))
            throw std::runtime_error("specify the HEPCAT checkout with --root");

        fs::create_directories(run.output);
        const auto start = std::chrono::steady_clock::now();
        run.output /=
            "run-" + std::to_string(run.seed) + "-" + std::to_string(start.time_since_epoch().count());
        if (!fs::create_directory(run.output))
            throw std::runtime_error("run directory already exists");
        std::cout << "QED amplitude construction\n"
                  << "  Phase-space points   " << notebook_output::number(run.engines.points)
                  << " per comparison\n"
                  << "  Random seed          " << run.seed << '\n'
                  << "  Output directory     " << run.output.string() << std::endl;
        if (run.construct_only)
            std::cout << "  External comparisons skipped (--construct-only).\n" << std::flush;

        const bool passed = run_families(run);

        const std::chrono::duration<double> elapsed = std::chrono::steady_clock::now() - start;
        std::cout << "\n"
                  << (passed ? "PASS" : "FAIL") << "  QED notebook selection\n"
                  << "  Total time           " << notebook_output::seconds(elapsed.count()) << '\n'
                  << "  Output directory     " << run.output.string() << '\n';
        return passed ? 0 : 1;
    } catch (const std::exception& error) {
        std::cerr << "QED run stopped: " << error.what() << '\n';
        return 2;
    }
}
