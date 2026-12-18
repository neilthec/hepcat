// Compile from the HEPCAT checkout, with the native library already built:
// c++ -std=c++17 -O2 -Icsource tests/SM-7-point/construct.cpp \
//     build/libhepcat_reduce.a -lgmpxx -lgmp -pthread -o build/sm7
// Prepare a restricted seed directory with tests/SM-6-point/sewing_seeds.py.
// Usage: sm7 ROOT SEEDS NEW_OUTPUT POINTS SEED WORKERS P1 ... P7 [MODE] [--state N]
// Use all-incoming names without helicity labels. The first two legs are incoming
// in the exported process. By default, run both signed and MadGraph comparisons.
// --signed-only permits small screens and --state N for a single helicity.
// --explicit-trees disables grouped sewing and the closed pure-gluon MHV formula.
// --freeze-only writes the exact sewn results without running a comparison.
// --mg-only and --export-only always use every massless-vector helicity.
// External projects require at least 10,000 points. For example:
// build/sm7 . results/seeds results/trial 100000 961877 4 e E h h h h h
//
// Only the restricted model files supply the spinor algebra. Save the complete
// expressions before opening any reference model. Never update the SM tables.

#include "hepcat.hpp"
#include "sewing_blocks.hpp"
#include "external_export.hpp"
#include "../SM-6-point/expression-archive.hpp"
#include <algorithm>
#include <charconv>
#include <chrono>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <limits>
#include <optional>
#include <string_view>

namespace {
using namespace hepcat;
namespace fs = std::filesystem;
using Legs = std::vector<std::string>;
using Clock = std::chrono::steady_clock;

// The eight-point sample uses the identical driver with a different arity.
// Neither executable reads complete lower amplitudes during sewing.
#ifdef HEPCAT_SM_EIGHT_POINT
constexpr int leg_count = 8;
#else
constexpr int leg_count = 7;
#endif
const auto process_name = "sm" + std::to_string(leg_count);
const auto usage = process_name + " ROOT SEEDS NEW_OUTPUT POINTS SEED WORKERS P1 ... P"
                 + std::to_string(leg_count)
                 + " [--freeze-only|--signed-only|--export-only|--mg-only] [--state N] [--explicit-trees]";

std::size_t number(std::string_view text) {
    std::size_t n = 0;
    const auto end = text.data() + text.size();
    const auto parsed = std::from_chars(text.data(), end, n);
    if (parsed.ec != std::errc{} || parsed.ptr != end) throw std::invalid_argument(usage);
    return n;
}

struct Run {
    fs::path root, seeds, output;
    std::size_t points, seed, workers;
    Legs legs;
    std::optional<std::size_t> state;
    bool signed_check = true, export_project = true, run_mg = true;
    bool explicit_trees = false;
};

Run arguments(int argc, char** argv) {
    constexpr int first_option = 7 + leg_count;
    if (argc < first_option) throw std::invalid_argument(usage);
    Run r{fs::canonical(argv[1]), fs::canonical(argv[2]), fs::absolute(argv[3]),
          number(argv[4]), number(argv[5]), number(argv[6]), Legs(argv+7, argv+first_option), {}};
    if (!r.points || !r.workers) throw std::invalid_argument(usage);
    bool mode = false;
    for (int i = first_option; i < argc; ++i) {
        const std::string_view flag = argv[i];
        if (flag == "--explicit-trees" && !r.explicit_trees) {
            r.explicit_trees = true;
            continue;
        }
        if (flag == "--state" && !r.state && i+1 < argc) {
            r.state = number(argv[++i]);
            continue;
        }
        if (mode) throw std::invalid_argument(usage);
        mode = true;
        if (flag == "--signed-only") r.export_project = r.run_mg = false;
        else if (flag == "--freeze-only") r.signed_check = r.export_project = r.run_mg = false;
        else if (flag == "--mg-only") r.signed_check = false;
        else if (flag == "--export-only") r.signed_check = r.run_mg = false;
        else throw std::invalid_argument(usage);
    }
    if (r.export_project && (r.state || r.points < 10000))
        throw std::invalid_argument("MadGraph export requires every helicity and at least 10000 points");
    return r;
}

std::ofstream writer(const fs::path& path) {
    std::ofstream out(path);
    out.exceptions(std::ios::badbit | std::ios::failbit);
    out.precision(std::numeric_limits<long double>::max_digits10);
    return out;
}

void status(const Run& r, const std::string& value) {
    auto out = writer(r.output / "status.tmp");
    out << value << '\n';
    out.close();
    fs::rename(r.output / "status.tmp", r.output / "status");
    std::cout << value << std::endl;
}

struct State {
    std::size_t index;
    std::string helicity;
    Legs legs, masses;
    fs::path file;
};

std::vector<State> states(const Run& r, const model& cubics) {
    std::vector<std::size_t> vectors;
    Legs masses;
    for (std::size_t i = 0; i < r.legs.size(); ++i) {
        // A vector with two massless helicities has two labeled entries
        // (e.g. A.+ and A.-), with no particle named A in the model.
        const auto& name = r.legs[i];
        const auto& particles = cubics.particles();
        const auto it = std::find_if(particles.begin(), particles.end(), [&](const auto& p) {
            return p.spin2 == 2 && p.mass == "0" &&
                   ((p.name == name + ".+" && p.antiname == name + ".-") ||
                    (p.name == name + ".-" && p.antiname == name + ".+"));
        });
        if (it != particles.end()) {
            masses.push_back(it->mass);
            vectors.push_back(i);
        } else {
            const auto& p = cubics.particle(name);
            if (p.spin2 == 2 && p.mass == "0")
                throw std::invalid_argument("Use bare particle names without helicity labels");
            masses.push_back(p.mass);
        }
    }
    const auto count = std::size_t{1} << vectors.size();
    if (r.state && *r.state >= count) throw std::invalid_argument("State index outside this family");
    std::vector<State> result;
    for (std::size_t n = 0; n < count; ++n) {
        if (r.state && *r.state != n) continue;
        auto legs = r.legs;
        std::string h;
        // Bit zero labels the first massless vector. Set bits select minus.
        for (std::size_t j = 0; j < vectors.size(); ++j) {
            const bool minus = (n >> j) & 1;
            h += minus ? '-' : '+';
            legs[vectors[j]] += minus ? ".-" : ".+";
        }
        result.push_back({n, h.empty() ? "none" : h, legs, masses,
                          r.output / "expressions" / (std::to_string(n) + ".expr")});
    }
    return result;
}

void require_complete(const model& input, std::size_t n, std::size_t rows) {
    if (input.is_feynman() || input.vertices().size() != rows ||
        std::any_of(input.vertices().begin(), input.vertices().end(), [n](const auto& v) {
            return v.legs.size() != n || v.pending_constructive_derivation;
        }))
        throw std::invalid_argument("Expected restricted complete cubic and four-point sewing inputs");
}

void sew(const Run& r, const model& cubics, const std::vector<State>& family) {
    const model four(r.seeds, 2, "SM");
    require_complete(cubics, 3, 71);
    require_complete(four, 4, 9);
    const auto blocks = generation::match_vector_blocks(cubics, four);
    if (!blocks || blocks->corrections != 9)
        throw std::runtime_error("Failed to match all nine four-point inputs");
    fs::copy_file(r.seeds / "sewing-inputs.json", r.output / "sewing-inputs.json");
    fs::create_directory(r.output / "expressions");
    auto report = writer(r.output / "construction.tsv");
    report << "state\thelicity\tlegs\ttrees\tcontractions\tcollected\tprojectors\tleaves\tseconds\tbytes\n";
    for (const auto& s : family) {
        std::cout << "Sewing " << s.index << " (" << s.helicity << ")" << std::endl;
        std::size_t count = 0;
        generation::sewing_reuse_report reuse;
        const auto start = Clock::now();
        const auto amp = r.explicit_trees
            ? generation::sew_matched_trees_explicit(*blocks, s.legs, count)
            : generation::sew_matched_trees(*blocks, s.legs, count, &reuse);
        const auto elapsed = std::chrono::duration<double>(Clock::now()-start).count();
        Algebra tree;
        const auto root = validation_detail::import_expression(tree, amp);
        auto out = writer(s.file.string() + ".tmp");
        sm_catalog::write_expression(out, tree, {s.legs, s.masses, root});
        out.close();
        fs::rename(s.file.string() + ".tmp", s.file);
        report << s.index << '\t' << s.helicity << '\t';
        for (std::size_t i = 0; i < s.legs.size(); ++i) report << (i ? "," : "") << s.legs[i];
        report << '\t' << count << '\t' << reuse.distinct_contractions << '\t' << reuse.collected_spin_terms
               << '\t' << reuse.reused_projectors << '\t' << amp.leaf_count() << '\t' << elapsed
               << '\t' << fs::file_size(s.file) << std::endl;
    }
    report.close();
}

amp_expression frozen(const State& s) {
    std::ifstream file(s.file);
    Algebra tree;
    const auto saved = sm_catalog::read_expression(file, tree);
    if (saved.particles != s.legs || saved.masses != s.masses)
        throw std::runtime_error("Frozen amplitude has the wrong external legs or masses");
    return amp_expression(tree, saved.root, saved.masses);
}

bool compare_signed(const Run& r, const model& cubics, const std::vector<State>& family) {
    const model reference(r.root / "tests/reference-models/calchep", 1, "Feynman");
    validation_options options;
    options.points = r.points;
    options.seed = r.seed;
    options.workers = r.workers;
    auto report = writer(r.output / "signed.tsv");
    report << "state\thelicity\tstatus\trequested\tcompared\tnonzero\tfailures\tseed\tmax_absolute\tmax_relative"
              "\treplays\treplay_max_absolute\treplay_max_relative\toutlier_seed\tfailure_seed\tdetail\n";
    bool complete = true;
    for (const auto& s : family) {
        numerical_check row{"Feynman"};
        try {
            amplitude check(s.legs, cubics);
            check.set_feynman_model(reference);
            row = check.screen_feynman(frozen(s), options);
        } catch (const std::exception& e) {
            row.detail = e.what();
        }
        const bool passed = row.status == check_outcome::pass && row.compared == r.points && !row.failures;
        complete &= passed;
        const auto outcome = passed ? "PASS" : row.status == check_outcome::fail ? "FAIL" : "UNRESOLVED";
        for (auto& c : row.detail) if (c == '\t' || c == '\r' || c == '\n') c = ' ';
        report << s.index << '\t' << s.helicity << '\t' << outcome << '\t' << r.points << '\t' << row.compared
               << '\t' << row.nonzero << '\t' << row.failures << '\t' << r.seed << '\t' << row.max_absolute_error
               << '\t' << row.max_relative_error << '\t' << row.replays << '\t' << row.max_replay_absolute_error
               << '\t' << row.max_replay_relative_error << '\t'
               << (row.first_raw_outlier_seed ? std::to_string(*row.first_raw_outlier_seed) : "") << '\t'
               << (row.first_failure_seed ? std::to_string(*row.first_failure_seed) : "") << '\t'
               << row.detail << std::endl;
        std::cout << "Signed " << s.index << " " << outcome << " " << row.compared << "/" << r.points
                  << " " << row.detail << std::endl;
    }
    report.close();
    return complete;
}

fs::path location(const char* key, const fs::path& fallback) {
    const char* value = std::getenv(key);
    return value && *value ? fs::absolute(value) : fallback;
}

bool external(const Run& r, const std::vector<State>& family) {
    external_options options;
    options.points = r.points;
    options.seed = r.seed;
    options.workers = r.workers;
    options.run_calchep = false;
    options.run_madgraph = true;
    options.madgraph_directory = location("HEPCAT_MADGRAPH_DIR", r.root.parent_path() / "MadGraph");
    options.madgraph_model = (r.root / "tests/reference-models/madgraph/sm").string();
    options.madgraph_parameter_rules["lamWS"] = 0;
    options.runtime_directory = r.root / "source/internal/export";
    options.template_directory = r.root / "csource/external_templates";
    if (const auto* value = std::getenv("HEPCAT_PYTHON")) options.python_executable = value;
    if (const auto* value = std::getenv("HEPCAT_CMAKE")) options.cmake_executable = value;
    options.progress = [](const std::string& stage) { std::cout << stage << std::endl; };
    spinas_export_options writer_options;
    writer_options.name = process_name;
    writer_options.expected_spin_sums = options.expected_spin_sums();
    writer_options.spinas_directory = location("HEPCAT_SPINAS_DIR", r.root.parent_path() / "spinas");
    writer_options.runtime_directory = options.runtime_directory;
    const model sm(r.root / "models", 1, "SM");
    const auto out = r.output / "project";
    const auto project = [&] {
        std::vector<spinas_component> components;
        for (const auto& s : family) components.push_back({s.legs, frozen(s)});
        return write_spinas_process(out, sm, components, writer_options);
    }();
    if (!project.complete_helicities || project.helicities.size() != family.size())
        throw std::runtime_error("Missing helicities in exported project");
    auto meta = writer(out / "measure.meta");
    meta << project.normalization << '\n';
    for (int spin : project.spin2) meta << spin << ' ';
    meta << '\n';
    for (const auto& h : project.helicities) {
        for (int spin : h) meta << spin << ' ';
        meta << '\n';
    }
    meta.close();
    write_external_project(project, sm, options);
    fs::copy_file(out / "madevent-config.json", r.output / "madevent-config.json");
    if (!r.run_mg) return true;

    // The standard comparison resets widths and tests each fixed helicity
    // and the polarization sum at the same phase-space points.
    auto save_logs = [&] {
        for (auto name : {"external-configure.log", "external-build-madgraph.log",
                          "madgraph-comparison.log", "madgraph-comparison.json"}) {
            const auto path = out / "build" / name;
            if (fs::is_regular_file(path)) fs::copy_file(path, r.output / name);
        }
    };
    external_report result;
    try {
        result = validate_external_project(project, options);
    } catch (...) {
        save_logs();
        throw;
    }
    save_logs();
    auto exits = writer(r.output / "engine-exits.tsv");
    exits << "configuration\tcalchep\tmadgraph\n" << result.configuration << "\tSKIPPED\t" << result.madgraph << '\n';
    exits.close();
    return result.passed() && result.seed == r.seed && result.points == r.points &&
           fs::file_size(r.output / "madgraph-comparison.json") > 0;
}
} // namespace

int main(int argc, char** argv) try {
    if (argc == 2 && std::string_view(argv[1]) == "--help") {
        std::cout << usage << '\n';
        return 0;
    }
    const auto r = arguments(argc, argv);
    if (!fs::create_directories(r.output)) throw std::runtime_error("Please supply a new output directory");
    try {
        status(r, "SEWING");
        if (r.explicit_trees) {
            std::cout << "Sewing each tree separately without the pure-gluon MHV shortcut.\n";
            writer(r.output / "explicit-trees") << "sew_matched_trees_explicit\n";
        }
        const model cubics(r.seeds, 1, "SM");
        const auto family = states(r, cubics);
        sew(r, cubics, family);
        status(r, "FROZEN");
        if (r.signed_check) {
            status(r, "COMPARING_SIGNED");
            if (!compare_signed(r, cubics, family)) {
                status(r, "SIGNED_INCOMPLETE");
                return 2;
            }
            status(r, "SIGNED_PASS");
        }
        if (r.export_project) {
            status(r, "EXPORTING");
            if (!external(r, family)) {
                status(r, "MG_INCOMPLETE");
                return 3;
            }
            status(r, !r.run_mg ? "EXPORTED" : r.signed_check ? "PASS" : "MG_PASS");
        }
        return 0;
    } catch (const std::exception& e) {
        writer(r.output / "error.txt") << e.what() << '\n';
        status(r, "ERROR");
        throw;
    }
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
