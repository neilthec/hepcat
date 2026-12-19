// C++ counterpart of SM-4-point-construction.nb. From the HEPCAT repository root:
//   cmake -S csource -B tests/results/native-reduce-build -DCMAKE_BUILD_TYPE=Release
//   cmake --build tests/results/native-reduce-build --target hepcat-sm-four-point --parallel
//   tests/results/native-reduce-build/hepcat-sm-four-point
//
// Try one family first by adding --family sm01_uUCc. Use --notebook-only for the
// notebook's 78 families, or run without options to include all flavor assignments.
// Numerical checks use 100,000 phase-space points by default. Set --points N to
// choose a different sample size (minimum 10,000).
// The default uses only model 1 to sew. Use --sewing-model DIR for an optional paired input.
// Use --method diagrams for the ordinary constructive diagrams.
// Each run prints its directory under tests/results/spinas-output/SM-4-point.
// In scores.tsv, notebook_weight and notebook_leaves are measured from the
// corresponding formula in SM model 2. Each family directory contains a readable
// spinor formula (.txt), a paper formula (.tex), a Mathematica HEPCAT file (.wl),
// the exact native expression (.expr), and the validation reports.
// Use --help for the SPINAS, CalcHEP, and MadGraph paths.
//
// Each catalog row describes one all-incoming amplitude. A family groups its
// helicities for the same physical two-to-two process. Start at construct_case
// for the physics and run_family for the complete set of comparisons.
//
// To add a process, add its construction and export to the Mathematica notebook.
// Process selections below contain only external particles, crossings and identifiers.
#include "hepcat.hpp"
#include "construction-progress.hpp"

#include <charconv>
#include <chrono>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <optional>
#include <set>
#include <sstream>

namespace fs = std::filesystem;
using namespace hepcat;

namespace {

struct notebook_case {
    std::string id, family;
    std::vector<std::string> particles, incoming, outgoing;
};

struct settings {
    fs::path root = fs::current_path(), output, spinas, sewing_dir;
    std::optional<sewing_model> sewing;
    std::string family;
    reconstruction_method method = reconstruction_method::automatic;
    std::size_t workers = 0;
    bool list = false, construct_only = false, notebook_only = false, require_size = false;
    external_options engines;
};

std::string species(const std::string &particle) {
    auto helicity = particle.find('.');
    return particle.substr(0, helicity);
}

// Construct one all-incoming amplitude from cubic and quartic interactions.
amplitude construct_case(const notebook_case &entry, const model &sm, const model &feynman,
                         const settings &run, const amp_expression &reference) {
    // Cross the last two analytic legs to compare with the physical process in the notebook.
    for (unsigned leg = 0; leg < 2; ++leg) {
        if (species(entry.particles[leg]) != entry.incoming[leg] ||
            species(sm.antiparticle(entry.particles[leg + 2])) != entry.outgoing[leg])
            throw std::runtime_error("Physical crossing disagrees with the notebook");
    }

    // Every four-point residue uses two cubics. Model 2 is a separate benchmark.
    auto process = run.sewing ? amplitude(entry.particles, *run.sewing)
                              : amplitude(entry.particles, sm, sm);
    process.set_feynman_model(feynman);
    construct_options construction;
    construction.progress = notebook_output::print_stage;
    construction.workers = run.workers;
    construction.method = run.method;
    construction.validation.points = run.engines.points;
    construction.validation.seed = run.engines.seed;

    construction.reference_amplitude = reference; // Used only in final validation.
    process.construct(construction);
    return process;
}

std::ofstream output(const fs::path &path);
void write_checks(std::ostream &out, const validation_report &report);

// Record both size measures so equal weighted scores can still be distinguished.
bool record_amplitude(const notebook_case &entry, const amplitude &process, const amp_expression &reference, const fs::path &directory,
                      std::ostream &log, std::ostream &scores) {
    const auto &report = process.last_construction();
    write_checks(log, report.validation);
    notebook_output::print_validation(report.validation);

    const auto &expression = process.final_amplitude();
    const auto weight = expression.complexity();
    const auto leaves = expression.leaf_count();
    const bool within = weight <= reference.complexity() && leaves <= reference.leaf_count();
    notebook_output::write_expression(directory / entry.id, expression);
    scores << entry.id << '\t' << entry.family << '\t' << (within ? "PASS" : "VALID_BUT_LONGER")
           << '\t' << weight << '\t' << reference.complexity() << '\t' << leaves << '\t'
           << reference.leaf_count() << '\t' << report.total_seconds << '\n' << std::flush;

    std::cout << "    " << (within ? "Within model size" : "Valid, larger than model") << "  Model size comparison\n"
              << "          Complexity " << notebook_output::number(weight)
              << " (target " << notebook_output::number(reference.complexity()) << "), leaves "
              << notebook_output::number(leaves) << " (target " << notebook_output::number(reference.leaf_count())
              << ")   " << notebook_output::seconds(report.total_seconds)
              << "\n    Formula files   " << entry.family << '/' << entry.id << ".txt"
              << "  (also .tex, .wl and .expr)" << std::endl;
    return within;
}

bool validate_family(const std::string &name, const std::vector<spinas_component> &generated,
                     const model &sm, const settings &config, const fs::path &directory,
                     std::ostream &log, std::ostream &scores) {
    spinas_export_options write;
    write.name = name;
    write.spinas_directory = fs::absolute(config.spinas);
    write.runtime_directory = config.engines.runtime_directory;
    notebook_output::print_stage("Exporting the family to SPINAS");
    write.expected_spin_sums = config.engines.expected_spin_sums();
    auto project = write_spinas_process(directory / "spinas", sm, generated, write);
    write_external_project(project, sm, config.engines);
    const auto external = validate_external_project(project, config.engines);

    // Preserve the reports before reclaiming a successful build.
    const auto build = project.directory / "build";
    for (const auto *filename :
         {"external-configure.log", "external-build-calchep.log", "external-build-madgraph.log",
          "calchep-comparison.log", "calchep-precision.json", "calchep-precision.log", "calchep-outliers.csv",
          "calchep-chart.csv", "madgraph-comparison.log", "madgraph-comparison.json"}) {
        if (fs::is_regular_file(build / filename))
            fs::copy_file(build / filename, directory / filename);
    }
    log << "External configure " << external.configuration << ", CalcHEP " << external.calchep << ", MadGraph "
        << external.madgraph << '\n';
    scores << "external\t" << name << '\t' << (external.passed() ? "PASS" : "FAILED") << "\t\t\t\t\t\n"
           << std::flush;
    if (external.passed())
        fs::remove_all(project.directory);
    return external.passed();
}

// Combine all helicities of the same physical process before comparing polarization sums.
bool run_family(const std::vector<notebook_case> &family, const model &sm, const model &feynman, const model &catalog,
                const settings &config, const fs::path &directory, std::ostream &scores) {
    const auto &name = family.front().family;
    fs::create_directories(directory);
    auto log = output(directory / "checks.txt");
    std::vector<spinas_component> generated;
    bool sizes_pass = true;
    std::size_t case_number = 0;

    for (const auto &entry : family) {
        const auto &legs = entry.particles;
        std::cout << "\n  Amplitude " << ++case_number << '/' << family.size() << "   " << entry.id
                  << "\n    All incoming   " << legs[0] << ", " << legs[1] << ", " << legs[2] << ", " << legs[3]
                  << std::endl;
        log << entry.id << '\n';
        try {
            const auto reference = catalog.retrieve_amplitude(legs);
            auto process = construct_case(entry, sm, feynman, config, reference);
            if (!record_amplitude(entry, process, reference, directory, log, scores))
                sizes_pass = false;
            generated.push_back({entry.particles, process.final_amplitude()});
        } catch (const std::exception &e) {
            scores << entry.id << '\t' << name << "\tUNRESOLVED\t\t\t\t\t\n" << std::flush;
            if (auto error = dynamic_cast<const construction_validation_error *>(&e)) {
                write_checks(log, error->report);
                notebook_output::print_validation(error->report);
            }
            log << e.what() << '\n';
            std::cerr << "    UNRESOLVED " << entry.id << ": " << e.what() << '\n';
        }
        log.flush();
    }
    if (generated.size() != family.size()) {
        if (!config.construct_only) {
            scores << "external\t" << name << "\tINCOMPLETE_FAMILY\t\t\t\t\t\n" << std::flush;
            std::cout << "  Skipping CalcHEP and MadGraph: " << generated.size() << '/' << family.size()
                      << " amplitudes available. See " << name << "/checks.txt" << std::endl;
        }
        return false;
    }
    if (config.construct_only)
        return !config.require_size || sizes_pass;

    std::cout << "\n  External comparisons" << std::endl;
    const bool external_pass = validate_family(name, generated, sm, config, directory, log, scores);
    return external_pass && (!config.require_size || sizes_pass);
}

// Command-line settings, catalog input, and persistent report formats.
std::uint64_t integer(const std::string &s) {
    std::uint64_t n = 0;
    auto parsed = std::from_chars(s.data(), s.data() + s.size(), n);
    if (parsed.ec != std::errc{} || parsed.ptr != s.data() + s.size())
        throw std::invalid_argument("Expected a nonnegative integer, got " + s);
    return n;
}

std::vector<std::string> split(const std::string &s, char separator) {
    std::istringstream in(s);
    std::vector<std::string> fields;
    for (std::string item; std::getline(in, item, separator);)
        fields.push_back(item);
    return fields;
}

settings options(int argc, char **argv) {
    settings config;
    config.engines.points = 100000;
    for (int i = 1; i < argc; ++i) {
        std::string arg = argv[i];
        if (arg == "--help") {
            std::cout << R"(Usage: hepcat-sm-four-point [options]

Choose the calculation
  --list             Print two tab-separated columns: family ID and ordered amplitude count.
  --family NAME      Run one family, for example sm01_uUCc.
  --notebook-only    Select the 78 families written out in the notebook.
                     The full catalog also includes their flavor and crossing assignments.
  --method NAME      Choose auto (default), diagrams (ordinary), ordered, or sewing.
  --sewing-model DIR Use the marked sewing pair. Model 2 still supplies the comparison.
  --require-size     Also require complexity and leaf count within the stored model sizes.
  --construct-only   Run the native checks and the model comparison.
                     The default run also checks CalcHEP and MadGraph.

Validation and output
  --points N         Phase-space points per comparison (default 100,000, minimum 10,000).
  --seed N           Reproduce a sample. The default uses the current time.
  --workers N        Construction and validation workers (external default up to two).
  --output DIR       Create a new run directory here. Each family has a readable
                     .txt formula and an exact .expr file for every amplitude.
  --root DIR         HEPCAT checkout (default is the current directory).

Installations
  --spinas DIR   --calchep DIR   --madgraph DIR   --python EXE   --cmake EXE
)";
            std::exit(0);
        }
        if (arg == "--list") {
            config.list = true;
            continue;
        }
        if (arg == "--notebook-only") {
            config.notebook_only = true;
            continue;
        }
        if (arg == "--require-size") { config.require_size = true; continue; }
        if (arg == "--construct-only") {
            config.construct_only = true;
            continue;
        }
        if (i + 1 == argc)
            throw std::invalid_argument("Missing value for " + arg);
        std::string v = argv[++i];
        if (arg == "--root")
            config.root = v;
        else if (arg == "--output")
            config.output = v;
        else if (arg == "--family")
            config.family = v;
        else if (arg == "--sewing-model" && config.sewing_dir.empty() && !v.empty())
            config.sewing_dir = v;
        else if (arg == "--method")
            config.method = notebook_output::method_option(v);
        else if (arg == "--workers")
            config.workers = integer(v);
        else if (arg == "--points")
            config.engines.points = integer(v);
        else if (arg == "--seed")
            config.engines.seed = integer(v);
        else if (arg == "--spinas")
            config.spinas = v;
        else if (arg == "--calchep")
            config.engines.calchep_directory = v;
        else if (arg == "--madgraph")
            config.engines.madgraph_directory = v;
        else if (arg == "--python")
            config.engines.python_executable = v;
        else if (arg == "--cmake")
            config.engines.cmake_executable = v;
        else
            throw std::invalid_argument("Unknown option " + arg);
    }
    config.root = fs::absolute(config.root).lexically_normal();
    if (config.engines.points < 10000)
        throw std::invalid_argument("Use at least 10,000 validation points");
    if (!config.engines.seed)
        config.engines.seed = std::chrono::system_clock::now().time_since_epoch().count();
    if (config.output.empty())
        config.output = config.root / "tests/results/spinas-output/SM-4-point";
    config.output = fs::absolute(config.output);
    if (config.spinas.empty())
        config.spinas = config.root.parent_path() / "spinas";
    if (config.engines.calchep_directory.empty())
        config.engines.calchep_directory = config.root.parent_path() / "CalcHEP/calchep_3.9.2";
    if (config.engines.madgraph_directory.empty())
        config.engines.madgraph_directory = config.root.parent_path() / "MadGraph";
    if (config.engines.python_executable == "python3") {
        std::ifstream launcher(config.engines.madgraph_directory / "bin/mg5_aMC");
        std::string line;
        if (std::getline(launcher, line) && line.rfind("#!/", 0) == 0) {
            fs::path interpreter(line.substr(2));
            if (interpreter.filename().string().rfind("python", 0) == 0 && fs::is_regular_file(interpreter))
                config.engines.python_executable = interpreter.string();
        }
    }
    config.engines.runtime_directory = config.root / "source/internal/export";
    config.engines.template_directory = config.root / "csource/external_templates";
    config.engines.calchep_model_directory = config.root / "tests/reference-models/calchep";
    config.engines.calchep_model_number = 1;
    config.engines.madgraph_model = (config.root / "tests/reference-models/madgraph/sm").string();
    // The constructive SM uses generation-diagonal quark mixing.
    config.engines.madgraph_parameter_rules["lamWS"] = 0;
    config.engines.workers = config.workers;
    config.engines.progress = notebook_output::print_stage;
    return config;
}

void write_checks(std::ostream &out, const validation_report &r) {
    out << "seed " << r.seed << "  requested " << r.requested << '\n';
    for (const auto &c : r.checks)
        out << notebook_output::status(c.status) << '\t' << c.kind << '\t' << c.label << '\t' << c.samples << '\t' << c.detail
            << '\n';
    for (const auto &n : r.numerical) {
        out << notebook_output::status(n.status) << '\t' << n.kind << '\t' << n.compared << " points, " << n.failures
            << " mismatches, max relative " << n.max_relative_error << ", max absolute " << n.max_absolute_error
            << ", precision replays " << n.replays << ", max replay absolute " << n.max_replay_absolute_error;
        if (n.first_failure_seed)
            out << ", first failed point seed " << *n.first_failure_seed;
        out << '\t' << n.detail << '\n';
    }
}

std::ofstream output(const fs::path &path) {
    std::ofstream stream(path);
    stream.exceptions(std::ios::failbit | std::ios::badbit);
    return stream;
}

using family_map = std::map<std::string, std::vector<notebook_case>>;

family_map select_families(const settings &config) {
    struct process_labels { const char *id, *family, *particles, *incoming, *outgoing; };
    static constexpr process_labels notebook[] = {
    {"sm01", "sm01_uUCc", "u,U,C,c", "u,U", "c,C"},
    {"sm02", "sm02_uUUu", "u,U,U,u", "u,U", "u,U"},
    {"sm03", "sm03_uUSs", "u,U,S,s", "u,U", "s,S"},
    {"sm04", "sm04_uUDd", "u,U,D,d", "u,U", "d,D"},
    {"sm05", "sm05_dDSs", "d,D,S,s", "d,D", "s,S"},
    {"sm06", "sm06_dDDd", "d,D,D,d", "d,D", "d,D"},
    {"sm07", "sm07_uUEe", "u,U,E,e", "u,U", "e,E"},
    {"sm08", "sm08_uUNene", "u,U,Ne,ne", "u,U", "ne,Ne"},
    {"sm09", "sm09_dDEe", "d,D,E,e", "d,D", "e,E"},
    {"sm10", "sm10_dDNene", "d,D,Ne,ne", "d,D", "ne,Ne"},
    {"sm11", "sm11_eEMm", "e,E,M,m", "e,E", "m,M"},
    {"sm12", "sm12_eEEe", "e,E,E,e", "e,E", "e,E"},
    {"sm13", "sm13_eENmnm", "e,E,Nm,nm", "e,E", "nm,Nm"},
    {"sm14", "sm14_eENene", "e,E,Ne,ne", "e,E", "ne,Ne"},
    {"sm15", "sm15_neNeNmnm", "ne,Ne,Nm,nm", "ne,Ne", "nm,Nm"},
    {"sm16", "sm16_neNeNene", "ne,Ne,Ne,ne", "ne,Ne", "ne,Ne"},
    {"sm17", "sm17_uDTb", "u,D,T,b", "u,D", "t,B"},
    {"sm18", "sm18_dULnl", "d,U,L,nl", "d,U", "l,Nl"},
    {"sm19", "sm19_mNmEne", "m,Nm,E,ne", "m,Nm", "e,Ne"},
    {"sm20", "sm20_eEhh", "e,E,h,h", "e,E", "h,h"},
    {"sm21", "sm21_uUhh", "u,U,h,h", "u,U", "h,h"},
    {"sm22", "sm22_dDhh", "d,D,h,h", "d,D", "h,h"},
    {"sm23P", "sm23_eEAh", "e,E,A.+,h", "e,E", "A,h"},
    {"sm23M", "sm23_eEAh", "e,E,A.-,h", "e,E", "A,h"},
    {"sm24P", "sm24_uUAh", "u,U,A.+,h", "u,U", "A,h"},
    {"sm24M", "sm24_uUAh", "u,U,A.-,h", "u,U", "A,h"},
    {"sm25P", "sm25_dDAh", "d,D,A.+,h", "d,D", "A,h"},
    {"sm25M", "sm25_dDAh", "d,D,A.-,h", "d,D", "A,h"},
    {"sm26", "sm26_eEZh", "e,E,Z,h", "e,E", "Z,h"},
    {"sm27", "sm27_neNeZh", "ne,Ne,Z,h", "ne,Ne", "Z,h"},
    {"sm28", "sm28_uUZh", "u,U,Z,h", "u,U", "Z,h"},
    {"sm29", "sm29_dDZh", "d,D,Z,h", "d,D", "Z,h"},
    {"sm30PP", "sm30_eEAA", "e,E,A.+,A.+", "e,E", "A,A"},
    {"sm30PM", "sm30_eEAA", "e,E,A.+,A.-", "e,E", "A,A"},
    {"sm30MP", "sm30_eEAA", "e,E,A.-,A.+", "e,E", "A,A"},
    {"sm30MM", "sm30_eEAA", "e,E,A.-,A.-", "e,E", "A,A"},
    {"sm31PP", "sm31_uUAA", "u,U,A.+,A.+", "u,U", "A,A"},
    {"sm31PM", "sm31_uUAA", "u,U,A.+,A.-", "u,U", "A,A"},
    {"sm31MP", "sm31_uUAA", "u,U,A.-,A.+", "u,U", "A,A"},
    {"sm31MM", "sm31_uUAA", "u,U,A.-,A.-", "u,U", "A,A"},
    {"sm32PP", "sm32_dDAA", "d,D,A.+,A.+", "d,D", "A,A"},
    {"sm32PM", "sm32_dDAA", "d,D,A.+,A.-", "d,D", "A,A"},
    {"sm32MP", "sm32_dDAA", "d,D,A.-,A.+", "d,D", "A,A"},
    {"sm32MM", "sm32_dDAA", "d,D,A.-,A.-", "d,D", "A,A"},
    {"sm33PP", "sm33_uUGG", "u,U,G.+,G.+", "u,U", "G,G"},
    {"sm33PM", "sm33_uUGG", "u,U,G.+,G.-", "u,U", "G,G"},
    {"sm33MP", "sm33_uUGG", "u,U,G.-,G.+", "u,U", "G,G"},
    {"sm33MM", "sm33_uUGG", "u,U,G.-,G.-", "u,U", "G,G"},
    {"sm34P", "sm34_AeZE", "A.+,e,Z,E", "A,e", "Z,e"},
    {"sm34M", "sm34_AeZE", "A.-,e,Z,E", "A,e", "Z,e"},
    {"sm35P", "sm35_AuZU", "A.+,u,Z,U", "A,u", "Z,u"},
    {"sm35M", "sm35_AuZU", "A.-,u,Z,U", "A,u", "Z,u"},
    {"sm36P", "sm36_AdZD", "A.+,d,Z,D", "A,d", "Z,d"},
    {"sm36M", "sm36_AdZD", "A.-,d,Z,D", "A,d", "Z,d"},
    {"sm37", "sm37_eEZZ", "e,E,Z,Z", "e,E", "Z,Z"},
    {"sm38", "sm38_neNeZZ", "ne,Ne,Z,Z", "ne,Ne", "Z,Z"},
    {"sm39", "sm39_uUZZ", "u,U,Z,Z", "u,U", "Z,Z"},
    {"sm40", "sm40_dDZZ", "d,D,Z,Z", "d,D", "Z,Z"},
    {"sm41", "sm41_eEWmWp", "e,E,W-,W+", "e,E", "W+,W-"},
    {"sm42", "sm42_neNeWmWp", "ne,Ne,W-,W+", "ne,Ne", "W+,W-"},
    {"sm43", "sm43_uUWmWp", "u,U,W-,W+", "u,U", "W+,W-"},
    {"sm44", "sm44_dDWmWp", "d,D,W-,W+", "d,D", "W+,W-"},
    {"sm45P", "sm45_hGUu", "h,G.+,U,u", "h,G", "u,U"},
    {"sm45M", "sm45_hGUu", "h,G.-,U,u", "h,G", "u,U"},
    {"sm46P", "sm46_hGDd", "h,G.+,D,d", "h,G", "d,D"},
    {"sm46M", "sm46_hGDd", "h,G.-,D,d", "h,G", "d,D"},
    {"sm47P", "sm47_GuZU", "G.+,u,Z,U", "G,u", "Z,u"},
    {"sm47M", "sm47_GuZU", "G.-,u,Z,U", "G,u", "Z,u"},
    {"sm48P", "sm48_GdZD", "G.+,d,Z,D", "G,d", "Z,d"},
    {"sm48M", "sm48_GdZD", "G.-,d,Z,D", "G,d", "Z,d"},
    {"sm49PP", "sm49_GuAU", "G.+,u,A.+,U", "G,u", "A,u"},
    {"sm49PM", "sm49_GuAU", "G.+,u,A.-,U", "G,u", "A,u"},
    {"sm49MP", "sm49_GuAU", "G.-,u,A.+,U", "G,u", "A,u"},
    {"sm49MM", "sm49_GuAU", "G.-,u,A.-,U", "G,u", "A,u"},
    {"sm50PP", "sm50_GdAD", "G.+,d,A.+,D", "G,d", "A,d"},
    {"sm50PM", "sm50_GdAD", "G.+,d,A.-,D", "G,d", "A,d"},
    {"sm50MP", "sm50_GdAD", "G.-,d,A.+,D", "G,d", "A,d"},
    {"sm50MM", "sm50_GdAD", "G.-,d,A.-,D", "G,d", "A,d"},
    {"sm51PP", "sm51_GuGU", "G.+,u,G.+,U", "G,u", "G,u"},
    {"sm51PM", "sm51_GuGU", "G.+,u,G.-,U", "G,u", "G,u"},
    {"sm51MP", "sm51_GuGU", "G.-,u,G.+,U", "G,u", "G,u"},
    {"sm51MM", "sm51_GuGU", "G.-,u,G.-,U", "G,u", "G,u"},
    {"sm52PP", "sm52_GdGD", "G.+,d,G.+,D", "G,d", "G,d"},
    {"sm52PM", "sm52_GdGD", "G.+,d,G.-,D", "G,d", "G,d"},
    {"sm52MP", "sm52_GdGD", "G.-,d,G.+,D", "G,d", "G,d"},
    {"sm52MM", "sm52_GdGD", "G.-,d,G.-,D", "G,d", "G,d"},
    {"sm53", "sm53_neEWmh", "ne,E,W-,h", "ne,E", "W+,h"},
    {"sm54", "sm54_uDWmh", "u,D,W-,h", "u,D", "W+,h"},
    {"sm55", "sm55_NeeWph", "Ne,e,W+,h", "Ne,e", "W-,h"},
    {"sm56", "sm56_UdWph", "U,d,W+,h", "U,d", "W-,h"},
    {"sm57P", "sm57_AWpUd", "A.+,W+,U,d", "A,W+", "u,D"},
    {"sm57M", "sm57_AWpUd", "A.-,W+,U,d", "A,W+", "u,D"},
    {"sm58P", "sm58_AWpNee", "A.+,W+,Ne,e", "A,W+", "ne,E"},
    {"sm58M", "sm58_AWpNee", "A.-,W+,Ne,e", "A,W+", "ne,E"},
    {"sm59P", "sm59_EneAWm", "E,ne,A.+,W-", "E,ne", "A,W+"},
    {"sm59M", "sm59_EneAWm", "E,ne,A.-,W-", "E,ne", "A,W+"},
    {"sm60", "sm60_EneZWm", "E,ne,Z,W-", "E,ne", "Z,W+"},
    {"sm61", "sm61_UdZWp", "U,d,Z,W+", "U,d", "Z,W-"},
    {"sm61C", "sm61C", "D,u,Z,W-", "D,u", "Z,W+"},
    {"sm62P", "sm62_GWpUd", "G.+,W+,U,d", "G,W+", "u,D"},
    {"sm62M", "sm62_GWpUd", "G.-,W+,U,d", "G,W+", "u,D"},
    {"sm63", "sm63_hhhh", "h,h,h,h", "h,h", "h,h"},
    {"sm64", "sm64_hhZZ", "h,h,Z,Z", "h,h", "Z,Z"},
    {"sm65", "sm65_hhWmWp", "h,h,W-,W+", "h,h", "W+,W-"},
    {"sm66P", "sm66_AhWpWm", "A.+,h,W+,W-", "A,h", "W-,W+"},
    {"sm66M", "sm66_AhWpWm", "A.-,h,W+,W-", "A,h", "W-,W+"},
    {"sm67", "sm67_ZhWpWm", "Z,h,W+,W-", "Z,h", "W-,W+"},
    {"sm68PP", "sm68_AAWmWp", "A.+,A.+,W-,W+", "A,A", "W+,W-"},
    {"sm68PM", "sm68_AAWmWp", "A.+,A.-,W-,W+", "A,A", "W+,W-"},
    {"sm68MP", "sm68_AAWmWp", "A.-,A.+,W-,W+", "A,A", "W+,W-"},
    {"sm68MM", "sm68_AAWmWp", "A.-,A.-,W-,W+", "A,A", "W+,W-"},
    {"sm69P", "sm69_AZWmWp", "A.+,Z,W-,W+", "A,Z", "W+,W-"},
    {"sm69M", "sm69_AZWmWp", "A.-,Z,W-,W+", "A,Z", "W+,W-"},
    {"sm70", "sm70_ZZZZ", "Z,Z,Z,Z", "Z,Z", "Z,Z"},
    {"sm71", "sm71_ZZWmWp", "Z,Z,W-,W+", "Z,Z", "W+,W-"},
    {"sm72", "sm72_WpWpWmWm", "W+,W+,W-,W-", "W+,W+", "W+,W+"},
    {"sm73PPPP", "sm73_GGGG", "G.+,G.+,G.+,G.+", "G,G", "G,G"},
    {"sm73PPPM", "sm73_GGGG", "G.+,G.+,G.+,G.-", "G,G", "G,G"},
    {"sm73PPMP", "sm73_GGGG", "G.+,G.+,G.-,G.+", "G,G", "G,G"},
    {"sm73PPMM", "sm73_GGGG", "G.+,G.+,G.-,G.-", "G,G", "G,G"},
    {"sm73PMPP", "sm73_GGGG", "G.+,G.-,G.+,G.+", "G,G", "G,G"},
    {"sm73PMPM", "sm73_GGGG", "G.+,G.-,G.+,G.-", "G,G", "G,G"},
    {"sm73PMMP", "sm73_GGGG", "G.+,G.-,G.-,G.+", "G,G", "G,G"},
    {"sm73PMMM", "sm73_GGGG", "G.+,G.-,G.-,G.-", "G,G", "G,G"},
    {"sm73MPPP", "sm73_GGGG", "G.-,G.+,G.+,G.+", "G,G", "G,G"},
    {"sm73MPPM", "sm73_GGGG", "G.-,G.+,G.+,G.-", "G,G", "G,G"},
    {"sm73MPMP", "sm73_GGGG", "G.-,G.+,G.-,G.+", "G,G", "G,G"},
    {"sm73MPMM", "sm73_GGGG", "G.-,G.+,G.-,G.-", "G,G", "G,G"},
    {"sm73MMPP", "sm73_GGGG", "G.-,G.-,G.+,G.+", "G,G", "G,G"},
    {"sm73MMPM", "sm73_GGGG", "G.-,G.-,G.+,G.-", "G,G", "G,G"},
    {"sm73MMMP", "sm73_GGGG", "G.-,G.-,G.-,G.+", "G,G", "G,G"},
    {"sm73MMMM", "sm73_GGGG", "G.-,G.-,G.-,G.-", "G,G", "G,G"},
    {"sm74", "sm74_uDene", "u,D,e,Ne", "u,D", "E,ne"},
    {"sm75", "sm75_NeeZWp", "Ne,e,Z,W+", "Ne,e", "Z,W-"},
    {"sm76P", "sm76_AWmDu", "A.+,W-,D,u", "A,W-", "d,U"},
    {"sm76M", "sm76_AWmDu", "A.-,W-,D,u", "A,W-", "d,U"},
    {"sm77P", "sm77_GWmDu", "G.+,W-,D,u", "G,W-", "d,U"},
    {"sm77M", "sm77_GWmDu", "G.-,W-,D,u", "G,W-", "d,U"},
    };
    static constexpr process_labels additional_flavors[] = {
    {"sm01_g06", "sm01_uUCc_g06", "u,U,T,t", "u,U", "t,T"},
    {"sm01_g18", "sm01_uUCc_g18", "c,C,T,t", "c,C", "t,T"},
    {"sm02_g12", "sm02_uUUu_g12", "c,C,C,c", "c,C", "c,C"},
    {"sm02_g24", "sm02_uUUu_g24", "t,T,T,t", "t,T", "t,T"},
    {"sm03_g06", "sm03_uUSs_g06", "u,U,B,b", "u,U", "b,B"},
    {"sm03_g12", "sm03_uUSs_g12", "c,C,D,d", "c,C", "d,D"},
    {"sm03_g18", "sm03_uUSs_g18", "c,C,B,b", "c,C", "b,B"},
    {"sm03_g24", "sm03_uUSs_g24", "t,T,D,d", "t,T", "d,D"},
    {"sm03_g30", "sm03_uUSs_g30", "t,T,S,s", "t,T", "s,S"},
    {"sm04_g12", "sm04_uUDd_g12", "c,C,S,s", "c,C", "s,S"},
    {"sm04_g24", "sm04_uUDd_g24", "t,T,B,b", "t,T", "b,B"},
    {"sm05_g06", "sm05_dDSs_g06", "d,D,B,b", "d,D", "b,B"},
    {"sm05_g18", "sm05_dDSs_g18", "s,S,B,b", "s,S", "b,B"},
    {"sm06_g12", "sm06_dDDd_g12", "s,S,S,s", "s,S", "s,S"},
    {"sm06_g24", "sm06_dDDd_g24", "b,B,B,b", "b,B", "b,B"},
    {"sm07_g02", "sm07_uUEe_g02", "u,U,M,m", "u,U", "m,M"},
    {"sm07_g04", "sm07_uUEe_g04", "u,U,L,l", "u,U", "l,L"},
    {"sm07_g12", "sm07_uUEe_g12", "c,C,E,e", "c,C", "e,E"},
    {"sm07_g14", "sm07_uUEe_g14", "c,C,M,m", "c,C", "m,M"},
    {"sm07_g16", "sm07_uUEe_g16", "c,C,L,l", "c,C", "l,L"},
    {"sm07_g24", "sm07_uUEe_g24", "t,T,E,e", "t,T", "e,E"},
    {"sm07_g26", "sm07_uUEe_g26", "t,T,M,m", "t,T", "m,M"},
    {"sm07_g28", "sm07_uUEe_g28", "t,T,L,l", "t,T", "l,L"},
    {"sm08_g02", "sm08_uUNene_g02", "u,U,Nm,nm", "u,U", "nm,Nm"},
    {"sm08_g04", "sm08_uUNene_g04", "u,U,Nl,nl", "u,U", "nl,Nl"},
    {"sm08_g12", "sm08_uUNene_g12", "c,C,Ne,ne", "c,C", "ne,Ne"},
    {"sm08_g14", "sm08_uUNene_g14", "c,C,Nm,nm", "c,C", "nm,Nm"},
    {"sm08_g16", "sm08_uUNene_g16", "c,C,Nl,nl", "c,C", "nl,Nl"},
    {"sm08_g24", "sm08_uUNene_g24", "t,T,Ne,ne", "t,T", "ne,Ne"},
    {"sm08_g26", "sm08_uUNene_g26", "t,T,Nm,nm", "t,T", "nm,Nm"},
    {"sm08_g28", "sm08_uUNene_g28", "t,T,Nl,nl", "t,T", "nl,Nl"},
    {"sm09_g02", "sm09_dDEe_g02", "d,D,M,m", "d,D", "m,M"},
    {"sm09_g04", "sm09_dDEe_g04", "d,D,L,l", "d,D", "l,L"},
    {"sm09_g12", "sm09_dDEe_g12", "s,S,E,e", "s,S", "e,E"},
    {"sm09_g14", "sm09_dDEe_g14", "s,S,M,m", "s,S", "m,M"},
    {"sm09_g16", "sm09_dDEe_g16", "s,S,L,l", "s,S", "l,L"},
    {"sm09_g24", "sm09_dDEe_g24", "b,B,E,e", "b,B", "e,E"},
    {"sm09_g26", "sm09_dDEe_g26", "b,B,M,m", "b,B", "m,M"},
    {"sm09_g28", "sm09_dDEe_g28", "b,B,L,l", "b,B", "l,L"},
    {"sm10_g02", "sm10_dDNene_g02", "d,D,Nm,nm", "d,D", "nm,Nm"},
    {"sm10_g04", "sm10_dDNene_g04", "d,D,Nl,nl", "d,D", "nl,Nl"},
    {"sm10_g12", "sm10_dDNene_g12", "s,S,Ne,ne", "s,S", "ne,Ne"},
    {"sm10_g14", "sm10_dDNene_g14", "s,S,Nm,nm", "s,S", "nm,Nm"},
    {"sm10_g16", "sm10_dDNene_g16", "s,S,Nl,nl", "s,S", "nl,Nl"},
    {"sm10_g24", "sm10_dDNene_g24", "b,B,Ne,ne", "b,B", "ne,Ne"},
    {"sm10_g26", "sm10_dDNene_g26", "b,B,Nm,nm", "b,B", "nm,Nm"},
    {"sm10_g28", "sm10_dDNene_g28", "b,B,Nl,nl", "b,B", "nl,Nl"},
    {"sm11_g01", "sm11_eEMm_g01", "e,E,L,l", "e,E", "l,L"},
    {"sm11_g03", "sm11_eEMm_g03", "m,M,L,l", "m,M", "l,L"},
    {"sm12_g02", "sm12_eEEe_g02", "m,M,M,m", "m,M", "m,M"},
    {"sm12_g04", "sm12_eEEe_g04", "l,L,L,l", "l,L", "l,L"},
    {"sm13_g01", "sm13_eENmnm_g01", "e,E,Nl,nl", "e,E", "nl,Nl"},
    {"sm13_g02", "sm13_eENmnm_g02", "m,M,Ne,ne", "m,M", "ne,Ne"},
    {"sm13_g03", "sm13_eENmnm_g03", "m,M,Nl,nl", "m,M", "nl,Nl"},
    {"sm13_g04", "sm13_eENmnm_g04", "l,L,Ne,ne", "l,L", "ne,Ne"},
    {"sm13_g05", "sm13_eENmnm_g05", "l,L,Nm,nm", "l,L", "nm,Nm"},
    {"sm14_g02", "sm14_eENene_g02", "m,M,Nm,nm", "m,M", "nm,Nm"},
    {"sm14_g04", "sm14_eENene_g04", "l,L,Nl,nl", "l,L", "nl,Nl"},
    {"sm15_g01", "sm15_neNeNmnm_g01", "ne,Ne,Nl,nl", "ne,Ne", "nl,Nl"},
    {"sm15_g03", "sm15_neNeNmnm_g03", "nm,Nm,Nl,nl", "nm,Nm", "nl,Nl"},
    {"sm16_g02", "sm16_neNeNene_g02", "nm,Nm,Nm,nm", "nm,Nm", "nm,Nm"},
    {"sm16_g04", "sm16_neNeNene_g04", "nl,Nl,Nl,nl", "nl,Nl", "nl,Nl"},
    {"sm17_g06", "sm17_uDTb_g06", "u,D,C,s", "u,D", "c,S"},
    {"sm17_g12", "sm17_uDTb_g12", "c,S,T,b", "c,S", "t,B"},
    {"sm17_g18", "sm17_uDTb_g18", "c,S,U,d", "c,S", "u,D"},
    {"sm17_g24", "sm17_uDTb_g24", "t,B,C,s", "t,B", "c,S"},
    {"sm17_g30", "sm17_uDTb_g30", "t,B,U,d", "t,B", "u,D"},
    {"sm18_g01", "sm18_dULnl_g01", "d,U,M,nm", "d,U", "m,Nm"},
    {"sm18_g03", "sm18_dULnl_g03", "d,U,E,ne", "d,U", "e,Ne"},
    {"sm18_g12", "sm18_dULnl_g12", "s,C,L,nl", "s,C", "l,Nl"},
    {"sm18_g13", "sm18_dULnl_g13", "s,C,M,nm", "s,C", "m,Nm"},
    {"sm18_g15", "sm18_dULnl_g15", "s,C,E,ne", "s,C", "e,Ne"},
    {"sm18_g24", "sm18_dULnl_g24", "b,T,L,nl", "b,T", "l,Nl"},
    {"sm18_g25", "sm18_dULnl_g25", "b,T,M,nm", "b,T", "m,Nm"},
    {"sm18_g27", "sm18_dULnl_g27", "b,T,E,ne", "b,T", "e,Ne"},
    {"sm19_g01", "sm19_mNmEne_g01", "l,Nl,E,ne", "l,Nl", "e,Ne"},
    {"sm19_g02", "sm19_mNmEne_g02", "e,Ne,M,nm", "e,Ne", "m,Nm"},
    {"sm19_g03", "sm19_mNmEne_g03", "l,Nl,M,nm", "l,Nl", "m,Nm"},
    {"sm19_g04", "sm19_mNmEne_g04", "e,Ne,L,nl", "e,Ne", "l,Nl"},
    {"sm19_g05", "sm19_mNmEne_g05", "m,Nm,L,nl", "m,Nm", "l,Nl"},
    {"sm20_g02", "sm20_eEhh_g02", "m,M,h,h", "m,M", "h,h"},
    {"sm20_g04", "sm20_eEhh_g04", "l,L,h,h", "l,L", "h,h"},
    {"sm21_g12", "sm21_uUhh_g12", "c,C,h,h", "c,C", "h,h"},
    {"sm21_g24", "sm21_uUhh_g24", "t,T,h,h", "t,T", "h,h"},
    {"sm22_g12", "sm22_dDhh_g12", "s,S,h,h", "s,S", "h,h"},
    {"sm22_g24", "sm22_dDhh_g24", "b,B,h,h", "b,B", "h,h"},
    {"sm23P_g02", "sm23_eEAh_g02", "m,M,A.+,h", "m,M", "A,h"},
    {"sm23M_g02", "sm23_eEAh_g02", "m,M,A.-,h", "m,M", "A,h"},
    {"sm23P_g04", "sm23_eEAh_g04", "l,L,A.+,h", "l,L", "A,h"},
    {"sm23M_g04", "sm23_eEAh_g04", "l,L,A.-,h", "l,L", "A,h"},
    {"sm24P_g12", "sm24_uUAh_g12", "c,C,A.+,h", "c,C", "A,h"},
    {"sm24M_g12", "sm24_uUAh_g12", "c,C,A.-,h", "c,C", "A,h"},
    {"sm24P_g24", "sm24_uUAh_g24", "t,T,A.+,h", "t,T", "A,h"},
    {"sm24M_g24", "sm24_uUAh_g24", "t,T,A.-,h", "t,T", "A,h"},
    {"sm25P_g12", "sm25_dDAh_g12", "s,S,A.+,h", "s,S", "A,h"},
    {"sm25M_g12", "sm25_dDAh_g12", "s,S,A.-,h", "s,S", "A,h"},
    {"sm25P_g24", "sm25_dDAh_g24", "b,B,A.+,h", "b,B", "A,h"},
    {"sm25M_g24", "sm25_dDAh_g24", "b,B,A.-,h", "b,B", "A,h"},
    {"sm26_g02", "sm26_eEZh_g02", "m,M,Z,h", "m,M", "Z,h"},
    {"sm26_g04", "sm26_eEZh_g04", "l,L,Z,h", "l,L", "Z,h"},
    {"sm27_g02", "sm27_neNeZh_g02", "nm,Nm,Z,h", "nm,Nm", "Z,h"},
    {"sm27_g04", "sm27_neNeZh_g04", "nl,Nl,Z,h", "nl,Nl", "Z,h"},
    {"sm28_g12", "sm28_uUZh_g12", "c,C,Z,h", "c,C", "Z,h"},
    {"sm28_g24", "sm28_uUZh_g24", "t,T,Z,h", "t,T", "Z,h"},
    {"sm29_g12", "sm29_dDZh_g12", "s,S,Z,h", "s,S", "Z,h"},
    {"sm29_g24", "sm29_dDZh_g24", "b,B,Z,h", "b,B", "Z,h"},
    {"sm30PP_g02", "sm30_eEAA_g02", "m,M,A.+,A.+", "m,M", "A,A"},
    {"sm30PM_g02", "sm30_eEAA_g02", "m,M,A.+,A.-", "m,M", "A,A"},
    {"sm30MP_g02", "sm30_eEAA_g02", "m,M,A.-,A.+", "m,M", "A,A"},
    {"sm30MM_g02", "sm30_eEAA_g02", "m,M,A.-,A.-", "m,M", "A,A"},
    {"sm30PP_g04", "sm30_eEAA_g04", "l,L,A.+,A.+", "l,L", "A,A"},
    {"sm30PM_g04", "sm30_eEAA_g04", "l,L,A.+,A.-", "l,L", "A,A"},
    {"sm30MP_g04", "sm30_eEAA_g04", "l,L,A.-,A.+", "l,L", "A,A"},
    {"sm30MM_g04", "sm30_eEAA_g04", "l,L,A.-,A.-", "l,L", "A,A"},
    {"sm31PP_g12", "sm31_uUAA_g12", "c,C,A.+,A.+", "c,C", "A,A"},
    {"sm31PM_g12", "sm31_uUAA_g12", "c,C,A.+,A.-", "c,C", "A,A"},
    {"sm31MP_g12", "sm31_uUAA_g12", "c,C,A.-,A.+", "c,C", "A,A"},
    {"sm31MM_g12", "sm31_uUAA_g12", "c,C,A.-,A.-", "c,C", "A,A"},
    {"sm31PP_g24", "sm31_uUAA_g24", "t,T,A.+,A.+", "t,T", "A,A"},
    {"sm31PM_g24", "sm31_uUAA_g24", "t,T,A.+,A.-", "t,T", "A,A"},
    {"sm31MP_g24", "sm31_uUAA_g24", "t,T,A.-,A.+", "t,T", "A,A"},
    {"sm31MM_g24", "sm31_uUAA_g24", "t,T,A.-,A.-", "t,T", "A,A"},
    {"sm32PP_g12", "sm32_dDAA_g12", "s,S,A.+,A.+", "s,S", "A,A"},
    {"sm32PM_g12", "sm32_dDAA_g12", "s,S,A.+,A.-", "s,S", "A,A"},
    {"sm32MP_g12", "sm32_dDAA_g12", "s,S,A.-,A.+", "s,S", "A,A"},
    {"sm32MM_g12", "sm32_dDAA_g12", "s,S,A.-,A.-", "s,S", "A,A"},
    {"sm32PP_g24", "sm32_dDAA_g24", "b,B,A.+,A.+", "b,B", "A,A"},
    {"sm32PM_g24", "sm32_dDAA_g24", "b,B,A.+,A.-", "b,B", "A,A"},
    {"sm32MP_g24", "sm32_dDAA_g24", "b,B,A.-,A.+", "b,B", "A,A"},
    {"sm32MM_g24", "sm32_dDAA_g24", "b,B,A.-,A.-", "b,B", "A,A"},
    {"sm33PP_g12", "sm33_uUGG_g12", "c,C,G.+,G.+", "c,C", "G,G"},
    {"sm33PM_g12", "sm33_uUGG_g12", "c,C,G.+,G.-", "c,C", "G,G"},
    {"sm33MP_g12", "sm33_uUGG_g12", "c,C,G.-,G.+", "c,C", "G,G"},
    {"sm33MM_g12", "sm33_uUGG_g12", "c,C,G.-,G.-", "c,C", "G,G"},
    {"sm33PP_g24", "sm33_uUGG_g24", "t,T,G.+,G.+", "t,T", "G,G"},
    {"sm33PM_g24", "sm33_uUGG_g24", "t,T,G.+,G.-", "t,T", "G,G"},
    {"sm33MP_g24", "sm33_uUGG_g24", "t,T,G.-,G.+", "t,T", "G,G"},
    {"sm33MM_g24", "sm33_uUGG_g24", "t,T,G.-,G.-", "t,T", "G,G"},
    {"sm34P_g02", "sm34_AeZE_g02", "A.+,m,Z,M", "A,m", "Z,m"},
    {"sm34M_g02", "sm34_AeZE_g02", "A.-,m,Z,M", "A,m", "Z,m"},
    {"sm34P_g04", "sm34_AeZE_g04", "A.+,l,Z,L", "A,l", "Z,l"},
    {"sm34M_g04", "sm34_AeZE_g04", "A.-,l,Z,L", "A,l", "Z,l"},
    {"sm35P_g12", "sm35_AuZU_g12", "A.+,c,Z,C", "A,c", "Z,c"},
    {"sm35M_g12", "sm35_AuZU_g12", "A.-,c,Z,C", "A,c", "Z,c"},
    {"sm35P_g24", "sm35_AuZU_g24", "A.+,t,Z,T", "A,t", "Z,t"},
    {"sm35M_g24", "sm35_AuZU_g24", "A.-,t,Z,T", "A,t", "Z,t"},
    {"sm36P_g12", "sm36_AdZD_g12", "A.+,s,Z,S", "A,s", "Z,s"},
    {"sm36M_g12", "sm36_AdZD_g12", "A.-,s,Z,S", "A,s", "Z,s"},
    {"sm36P_g24", "sm36_AdZD_g24", "A.+,b,Z,B", "A,b", "Z,b"},
    {"sm36M_g24", "sm36_AdZD_g24", "A.-,b,Z,B", "A,b", "Z,b"},
    {"sm37_g02", "sm37_eEZZ_g02", "m,M,Z,Z", "m,M", "Z,Z"},
    {"sm37_g04", "sm37_eEZZ_g04", "l,L,Z,Z", "l,L", "Z,Z"},
    {"sm38_g02", "sm38_neNeZZ_g02", "nm,Nm,Z,Z", "nm,Nm", "Z,Z"},
    {"sm38_g04", "sm38_neNeZZ_g04", "nl,Nl,Z,Z", "nl,Nl", "Z,Z"},
    {"sm39_g12", "sm39_uUZZ_g12", "c,C,Z,Z", "c,C", "Z,Z"},
    {"sm39_g24", "sm39_uUZZ_g24", "t,T,Z,Z", "t,T", "Z,Z"},
    {"sm40_g12", "sm40_dDZZ_g12", "s,S,Z,Z", "s,S", "Z,Z"},
    {"sm40_g24", "sm40_dDZZ_g24", "b,B,Z,Z", "b,B", "Z,Z"},
    {"sm41_g02", "sm41_eEWmWp_g02", "m,M,W-,W+", "m,M", "W+,W-"},
    {"sm41_g04", "sm41_eEWmWp_g04", "l,L,W-,W+", "l,L", "W+,W-"},
    {"sm42_g02", "sm42_neNeWmWp_g02", "nm,Nm,W-,W+", "nm,Nm", "W+,W-"},
    {"sm42_g04", "sm42_neNeWmWp_g04", "nl,Nl,W-,W+", "nl,Nl", "W+,W-"},
    {"sm43_g12", "sm43_uUWmWp_g12", "c,C,W-,W+", "c,C", "W+,W-"},
    {"sm43_g24", "sm43_uUWmWp_g24", "t,T,W-,W+", "t,T", "W+,W-"},
    {"sm44_g12", "sm44_dDWmWp_g12", "s,S,W-,W+", "s,S", "W+,W-"},
    {"sm44_g24", "sm44_dDWmWp_g24", "b,B,W-,W+", "b,B", "W+,W-"},
    {"sm45P_g12", "sm45_hGUu_g12", "h,G.+,C,c", "h,G", "c,C"},
    {"sm45M_g12", "sm45_hGUu_g12", "h,G.-,C,c", "h,G", "c,C"},
    {"sm45P_g24", "sm45_hGUu_g24", "h,G.+,T,t", "h,G", "t,T"},
    {"sm45M_g24", "sm45_hGUu_g24", "h,G.-,T,t", "h,G", "t,T"},
    {"sm46P_g12", "sm46_hGDd_g12", "h,G.+,S,s", "h,G", "s,S"},
    {"sm46M_g12", "sm46_hGDd_g12", "h,G.-,S,s", "h,G", "s,S"},
    {"sm46P_g24", "sm46_hGDd_g24", "h,G.+,B,b", "h,G", "b,B"},
    {"sm46M_g24", "sm46_hGDd_g24", "h,G.-,B,b", "h,G", "b,B"},
    {"sm47P_g12", "sm47_GuZU_g12", "G.+,c,Z,C", "G,c", "Z,c"},
    {"sm47M_g12", "sm47_GuZU_g12", "G.-,c,Z,C", "G,c", "Z,c"},
    {"sm47P_g24", "sm47_GuZU_g24", "G.+,t,Z,T", "G,t", "Z,t"},
    {"sm47M_g24", "sm47_GuZU_g24", "G.-,t,Z,T", "G,t", "Z,t"},
    {"sm48P_g12", "sm48_GdZD_g12", "G.+,s,Z,S", "G,s", "Z,s"},
    {"sm48M_g12", "sm48_GdZD_g12", "G.-,s,Z,S", "G,s", "Z,s"},
    {"sm48P_g24", "sm48_GdZD_g24", "G.+,b,Z,B", "G,b", "Z,b"},
    {"sm48M_g24", "sm48_GdZD_g24", "G.-,b,Z,B", "G,b", "Z,b"},
    {"sm49PP_g12", "sm49_GuAU_g12", "G.+,c,A.+,C", "G,c", "A,c"},
    {"sm49PM_g12", "sm49_GuAU_g12", "G.+,c,A.-,C", "G,c", "A,c"},
    {"sm49MP_g12", "sm49_GuAU_g12", "G.-,c,A.+,C", "G,c", "A,c"},
    {"sm49MM_g12", "sm49_GuAU_g12", "G.-,c,A.-,C", "G,c", "A,c"},
    {"sm49PP_g24", "sm49_GuAU_g24", "G.+,t,A.+,T", "G,t", "A,t"},
    {"sm49PM_g24", "sm49_GuAU_g24", "G.+,t,A.-,T", "G,t", "A,t"},
    {"sm49MP_g24", "sm49_GuAU_g24", "G.-,t,A.+,T", "G,t", "A,t"},
    {"sm49MM_g24", "sm49_GuAU_g24", "G.-,t,A.-,T", "G,t", "A,t"},
    {"sm50PP_g12", "sm50_GdAD_g12", "G.+,s,A.+,S", "G,s", "A,s"},
    {"sm50PM_g12", "sm50_GdAD_g12", "G.+,s,A.-,S", "G,s", "A,s"},
    {"sm50MP_g12", "sm50_GdAD_g12", "G.-,s,A.+,S", "G,s", "A,s"},
    {"sm50MM_g12", "sm50_GdAD_g12", "G.-,s,A.-,S", "G,s", "A,s"},
    {"sm50PP_g24", "sm50_GdAD_g24", "G.+,b,A.+,B", "G,b", "A,b"},
    {"sm50PM_g24", "sm50_GdAD_g24", "G.+,b,A.-,B", "G,b", "A,b"},
    {"sm50MP_g24", "sm50_GdAD_g24", "G.-,b,A.+,B", "G,b", "A,b"},
    {"sm50MM_g24", "sm50_GdAD_g24", "G.-,b,A.-,B", "G,b", "A,b"},
    {"sm52PP_g12", "sm52_GdGD_g12", "G.+,s,G.+,S", "G,s", "G,s"},
    {"sm52PM_g12", "sm52_GdGD_g12", "G.+,s,G.-,S", "G,s", "G,s"},
    {"sm52MP_g12", "sm52_GdGD_g12", "G.-,s,G.+,S", "G,s", "G,s"},
    {"sm52MM_g12", "sm52_GdGD_g12", "G.-,s,G.-,S", "G,s", "G,s"},
    {"sm52PP_g24", "sm52_GdGD_g24", "G.+,b,G.+,B", "G,b", "G,b"},
    {"sm52PM_g24", "sm52_GdGD_g24", "G.+,b,G.-,B", "G,b", "G,b"},
    {"sm52MP_g24", "sm52_GdGD_g24", "G.-,b,G.+,B", "G,b", "G,b"},
    {"sm52MM_g24", "sm52_GdGD_g24", "G.-,b,G.-,B", "G,b", "G,b"},
    {"sm53_g02", "sm53_neEWmh_g02", "nm,M,W-,h", "nm,M", "W+,h"},
    {"sm53_g04", "sm53_neEWmh_g04", "nl,L,W-,h", "nl,L", "W+,h"},
    {"sm54_g12", "sm54_uDWmh_g12", "c,S,W-,h", "c,S", "W+,h"},
    {"sm54_g24", "sm54_uDWmh_g24", "t,B,W-,h", "t,B", "W+,h"},
    {"sm55_g02", "sm55_NeeWph_g02", "Nm,m,W+,h", "Nm,m", "W-,h"},
    {"sm55_g04", "sm55_NeeWph_g04", "Nl,l,W+,h", "Nl,l", "W-,h"},
    {"sm56_g12", "sm56_UdWph_g12", "C,s,W+,h", "C,s", "W-,h"},
    {"sm56_g24", "sm56_UdWph_g24", "T,b,W+,h", "T,b", "W-,h"},
    {"sm57P_g12", "sm57_AWpUd_g12", "A.+,W+,C,s", "A,W+", "c,S"},
    {"sm57M_g12", "sm57_AWpUd_g12", "A.-,W+,C,s", "A,W+", "c,S"},
    {"sm57P_g24", "sm57_AWpUd_g24", "A.+,W+,T,b", "A,W+", "t,B"},
    {"sm57M_g24", "sm57_AWpUd_g24", "A.-,W+,T,b", "A,W+", "t,B"},
    {"sm58P_g02", "sm58_AWpNee_g02", "A.+,W+,Nm,m", "A,W+", "nm,M"},
    {"sm58M_g02", "sm58_AWpNee_g02", "A.-,W+,Nm,m", "A,W+", "nm,M"},
    {"sm58P_g04", "sm58_AWpNee_g04", "A.+,W+,Nl,l", "A,W+", "nl,L"},
    {"sm58M_g04", "sm58_AWpNee_g04", "A.-,W+,Nl,l", "A,W+", "nl,L"},
    {"sm59P_g02", "sm59_EneAWm_g02", "M,nm,A.+,W-", "M,nm", "A,W+"},
    {"sm59M_g02", "sm59_EneAWm_g02", "M,nm,A.-,W-", "M,nm", "A,W+"},
    {"sm59P_g04", "sm59_EneAWm_g04", "L,nl,A.+,W-", "L,nl", "A,W+"},
    {"sm59M_g04", "sm59_EneAWm_g04", "L,nl,A.-,W-", "L,nl", "A,W+"},
    {"sm60_g02", "sm60_EneZWm_g02", "M,nm,Z,W-", "M,nm", "Z,W+"},
    {"sm60_g04", "sm60_EneZWm_g04", "L,nl,Z,W-", "L,nl", "Z,W+"},
    {"sm61_g12", "sm61_UdZWp_g12", "C,s,Z,W+", "C,s", "Z,W-"},
    {"sm61_g24", "sm61_UdZWp_g24", "T,b,Z,W+", "T,b", "Z,W-"},
    {"sm61C_g12", "sm61C_g12", "S,c,Z,W-", "S,c", "Z,W+"},
    {"sm61C_g24", "sm61C_g24", "B,t,Z,W-", "B,t", "Z,W+"},
    {"sm62P_g12", "sm62_GWpUd_g12", "G.+,W+,C,s", "G,W+", "c,S"},
    {"sm62M_g12", "sm62_GWpUd_g12", "G.-,W+,C,s", "G,W+", "c,S"},
    {"sm62P_g24", "sm62_GWpUd_g24", "G.+,W+,T,b", "G,W+", "t,B"},
    {"sm62M_g24", "sm62_GWpUd_g24", "G.-,W+,T,b", "G,W+", "t,B"},
    {"sm74_g02", "sm74_uDene_g02", "u,D,m,Nm", "u,D", "M,nm"},
    {"sm74_g04", "sm74_uDene_g04", "u,D,l,Nl", "u,D", "L,nl"},
    {"sm74_g12", "sm74_uDene_g12", "c,S,e,Ne", "c,S", "E,ne"},
    {"sm74_g14", "sm74_uDene_g14", "c,S,m,Nm", "c,S", "M,nm"},
    {"sm74_g16", "sm74_uDene_g16", "c,S,l,Nl", "c,S", "L,nl"},
    {"sm74_g24", "sm74_uDene_g24", "t,B,e,Ne", "t,B", "E,ne"},
    {"sm74_g26", "sm74_uDene_g26", "t,B,m,Nm", "t,B", "M,nm"},
    {"sm74_g28", "sm74_uDene_g28", "t,B,l,Nl", "t,B", "L,nl"},
    {"sm75_g02", "sm75_NeeZWp_g02", "Nm,m,Z,W+", "Nm,m", "Z,W-"},
    {"sm75_g04", "sm75_NeeZWp_g04", "Nl,l,Z,W+", "Nl,l", "Z,W-"},
    {"sm76P_g12", "sm76_AWmDu_g12", "A.+,W-,S,c", "A,W-", "s,C"},
    {"sm76M_g12", "sm76_AWmDu_g12", "A.-,W-,S,c", "A,W-", "s,C"},
    {"sm76P_g24", "sm76_AWmDu_g24", "A.+,W-,B,t", "A,W-", "b,T"},
    {"sm76M_g24", "sm76_AWmDu_g24", "A.-,W-,B,t", "A,W-", "b,T"},
    {"sm77P_g12", "sm77_GWmDu_g12", "G.+,W-,S,c", "G,W-", "s,C"},
    {"sm77M_g12", "sm77_GWmDu_g12", "G.-,W-,S,c", "G,W-", "s,C"},
    {"sm77P_g24", "sm77_GWmDu_g24", "G.+,W-,B,t", "G,W-", "b,T"},
    {"sm77M_g24", "sm77_GWmDu_g24", "G.-,W-,B,t", "G,W-", "b,T"},
    };
    family_map selected;
    const auto add = [&](const auto& labels) {
        for (const auto& row : labels) {
            if (config.family.empty() || config.family == row.family)
                selected[row.family].push_back({row.id, row.family, split(row.particles, ','),
                                                split(row.incoming, ','), split(row.outgoing, ',')});
        }
    };
    add(notebook);
    if (!config.notebook_only) add(additional_flavors);
    if (selected.empty())
        throw std::invalid_argument("Unknown notebook family " + config.family);
    return selected;
}

int run_notebook(settings config, const family_map &selected) {
    const auto start = std::chrono::steady_clock::now();
    fs::create_directories(config.output);
    const auto run = "run-" + std::to_string(std::chrono::system_clock::now().time_since_epoch().count());
    auto dir = config.output / run;
    for (unsigned suffix = 1; !fs::create_directory(dir); ++suffix)
        dir = config.output / (run + "-" + std::to_string(suffix));
    std::size_t cases = 0;
    for (const auto &family : selected)
        cases += family.second.size();
    std::cout << "Standard Model four-point amplitudes\n"
              << "  Selection    " << cases << (cases == 1 ? " amplitude in " : " amplitudes in ")
              << selected.size() << (selected.size() == 1 ? " family" : " families") << '\n'
              << "  Validation   " << notebook_output::number(config.engines.points)
              << " phase-space points per numerical comparison\n"
              << "  Seed         " << *config.engines.seed << '\n'
              << "  Output       " << dir.string() << '\n';
    if (config.construct_only)
        std::cout << "  Mode         Native checks only. CalcHEP and MadGraph skipped (--construct-only).\n";
    std::cout << std::endl;
    notebook_output::print_stage("Loading the elementary SM and the independent Feynman model");
    const bool sew = config.method == reconstruction_method::automatic || config.method == reconstruction_method::sewing;
    const bool paired = sew && !config.sewing_dir.empty();
    const model sm(paired ? config.sewing_dir : config.root / "models", 1, "SM");
    if (paired) {
        const model four(config.sewing_dir, 2, "SM");
        if (!sm.is_sewing_cubic() || !four.is_sewing_four_point())
            throw std::invalid_argument("Use the pair generated by hepcat-write-sewing-model.");
        config.sewing = make_sewing_model(sm, four);
        std::cout << "Sewing inputs from " << config.sewing_dir << '\n';
    } else if (sew) {
        config.sewing = make_sewing_model(sm);
        std::cout << "Sewing from SM model 1 alone. Model 2 supplies the comparison.\n";
    }
    const model catalog(config.root / "models", 2, sm.parameter_scope(), 4);
    const model feynman(config.engines.calchep_model_directory, 1, "Feynman");
    auto scores = output(dir / "scores.tsv");
    scores << "case\tfamily\tstatus\tweight\tnotebook_weight\tleaves\tnotebook_leaves\tseconds\n";
    std::size_t family_number = 0, passed = 0;
    for (const auto &[name, group] : selected) {
        const auto &process = group.front();
        std::cout << "\nFamily " << ++family_number << '/' << selected.size() << "   "
                  << process.incoming[0] << ' ' << process.incoming[1] << " -> "
                  << process.outgoing[0] << ' ' << process.outgoing[1] << "   [" << name << ']'
                  << std::endl;
        try {
            const bool ok = run_family(group, sm, feynman, catalog, config, dir / name, scores);
            passed += ok;
            std::cout << "\n  " << (ok ? "PASS" : "FAIL") << "  " << name
                      << "   Details in " << name << "/checks.txt" << std::endl;
        } catch (const std::exception &e) {
            std::cerr << "UNRESOLVED " << name << ": " << e.what() << '\n';
            scores << "external\t" << name << "\tUNRESOLVED\t\t\t\t\t\n";
            output(dir / name / "error.txt") << e.what() << '\n';
        }
    }
    const bool ok = passed == selected.size();
    const auto seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    std::cout << "\nSM four-point summary\n"
              << "  Result       " << (ok ? "PASS" : "FAIL") << "   " << passed << '/' << selected.size()
              << (selected.size() == 1 ? " family passed" : " families passed") << '\n'
              << "  Elapsed      " << notebook_output::seconds(seconds) << '\n'
              << "  Scores       " << (dir / "scores.tsv").string() << std::endl;
    return ok ? 0 : 1;
}
} // namespace

int main(int argc, char **argv) {
    try {
        const auto config = options(argc, argv);
        const auto selected = select_families(config);
        if (config.list) {
            for (const auto &[name, group] : selected)
                std::cout << name << '\t' << group.size() << '\n';
            return 0;
        }
        return run_notebook(config, selected);
    } catch (const std::exception &e) {
        std::cerr << e.what() << '\n';
        return 2;
    }
}
