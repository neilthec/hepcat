// Compare a complete family with MadGraph. CalcHEP is required at four and five
// points and is available at six points by appending --with-calchep.
// See run.slurm for the campaign invocation. Each run writes into a fresh output directory.
#include "external_export.hpp"
#include "expression-archive.hpp"
#include <algorithm>
#include <charconv>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <set>
#include <sstream>
#include <stdexcept>
#include <unistd.h>

namespace fs = std::filesystem;
using namespace hepcat;

namespace {
std::ifstream input(const fs::path& file) {
    std::ifstream stream(file);
    if (!stream) throw std::runtime_error("Cannot read " + file.string());
    return stream;
}

void write_text(const fs::path& file, const std::string& text) {
    std::ofstream stream(file);
    stream.exceptions(std::ios::badbit | std::ios::failbit);
    stream << text;
    stream.close();
}

std::vector<std::string> split(const std::string& value, char delimiter) {
    std::vector<std::string> fields;
    std::istringstream stream(value);
    for (std::string field; std::getline(stream, field, delimiter);)
        fields.emplace_back(std::move(field));
    return fields;
}

std::uint64_t number(const std::string& text) {
    std::uint64_t result = 0;
    const auto end = text.data() + text.size();
    const auto parsed = std::from_chars(text.data(), end, result);
    if (parsed.ec != std::errc() || parsed.ptr != end)
        throw std::runtime_error("Expected a nonnegative integer: " + text);
    return result;
}

bool contains_line(const fs::path& file, const std::string& value) {
    auto stream = input(file);
    std::string line;
    while (std::getline(stream, line)) if (line == value) return true;
    return false;
}

amp_expression signed_expression(const fs::path& dir, const std::vector<std::string>& legs,
                                 const std::vector<std::string>& masses, std::size_t points) {
    std::string declaration = "All-incoming legs";
    for (const auto& leg : legs) declaration += " " + leg;
    if (!contains_line(dir / "status", "NATIVE_PASS") || !contains_line(dir / "inputs.txt", declaration))
        throw std::runtime_error("Missing or mismatched native receipt in " + dir.string());
    auto report = input(dir / "validation.txt");
    bool signed_pass = false;
    for (std::string line; std::getline(report, line);) {
        if (line.rfind("Feynman\t", 0) != 0) continue;
        const auto fields = split(line, '\t');
        if (fields.size() >= 5 && fields[1] == "PASS" && number(fields[2]) >= points && fields[4] == "0")
            signed_pass = true;
    }
    if (!signed_pass) throw std::runtime_error("Signed Feynman comparison incomplete in " + dir.string());
    auto file = input(dir / "amplitude.expr");
    const std::string graph_header = "HEPCAT-EXPRESSION-GRAPH";
    std::string prefix(graph_header.size(), ' ');
    file.read(prefix.data(), prefix.size());
    file.clear();
    file.seekg(0);
    if (prefix == graph_header) {
        Algebra arena;
        const auto graph = sm_catalog::read_expression(file, arena);
        if (graph.particles != legs || graph.masses != masses)
            throw std::runtime_error("Frozen expression has different legs or masses in " + dir.string());
        return amp_expression(arena, graph.root, masses);
    }
    std::string expression{std::istreambuf_iterator<char>(file), {}};
    if (expression.find_first_not_of(" \t\r\n") == std::string::npos)
        throw std::runtime_error("Empty native expression in " + dir.string());
    return amp_expression(expression, masses);
}

std::vector<spinas_component> read_family(const model& sm, const fs::path& manifest,
        const std::string& family, const fs::path& native, std::size_t points, std::size_t leg_count) {
    auto stream = input(manifest);
    std::string line;
    std::getline(stream, line);
    const auto header = split(line, '\t');
    if (header.size() < 4 || header[0] != "sector" || header[1] != "family" ||
        header[2] != "helicity" || header[3] != "legs")
        throw std::runtime_error("Unexpected manifest header in " + manifest.string());
    std::vector<spinas_component> result;
    std::vector<std::string> base;
    std::set<std::string> labels;
    std::size_t required = 0;
    while (std::getline(stream, line)) {
        const auto fields = split(line, '\t');
        if (fields.size() < 4) throw std::runtime_error("Incomplete manifest row");
        if (fields[1] != family) continue;
        const auto legs = split(fields[3], ',');
        if (legs.size() != leg_count) throw std::runtime_error("Unexpected external leg count");
        std::vector<std::string> masses, particles;
        std::string helicity;
        for (const auto& leg : legs) {
            const auto& particle = sm.particle(leg);
            masses.push_back(particle.mass);
            if (particle.spin2 == 2 && particle.mass == "0") {
                if (leg.size() <= 2 || leg[leg.size()-2] != '.' || (leg.back() != '+' && leg.back() != '-'))
                    throw std::runtime_error("Missing vector helicity for " + leg);
                helicity += leg.back();
                particles.push_back(leg.substr(0, leg.size()-2));
            } else particles.push_back(leg);
        }
        if (result.empty()) {
            required = std::size_t{1} << helicity.size();
            base = particles;
        }
        if (helicity.empty()) helicity = "none";
        if (base != particles || fields[2] != helicity || !labels.insert(helicity).second)
            throw std::runtime_error("Inconsistent or duplicate helicities in " + family);
        result.push_back({legs, signed_expression(native / helicity, legs, masses, points)});
    }
    if (result.empty() || result.size() != required)
        throw std::runtime_error("Missing labeled helicities for " + family);
    return result;
}

fs::path location(const char* setting, const fs::path& fallback) {
    const auto* value = std::getenv(setting);
    return value && *value ? fs::absolute(value) : fallback;
}

fs::path new_project(const fs::path& output) {
    const char* scratch = std::getenv("HEPCAT_TMPDIR");
    if (!scratch || !*scratch) return output / "spinas";
    auto name = (fs::canonical(scratch) / "hepcat-sm6-XXXXXX").string();
    if (!::mkdtemp(name.data())) throw std::runtime_error("Cannot create scratch directory in " + std::string(scratch));
    return name;
}

void save_reports(const fs::path& project, const fs::path& output) {
    for (const auto& name : {"madevent-config.json", "calchep-replay.json"})
        if (fs::is_regular_file(project / name)) fs::copy_file(project / name, output / name);
    for (const auto& name : {"external-configure.log", "external-build-calchep.log", "external-build-madgraph.log",
            "calchep-comparison.log", "calchep-precision.json", "calchep-precision.log", "calchep-outliers.csv",
            "calchep-chart.csv", "madgraph-comparison.log", "madgraph-comparison.json"})
        if (fs::is_regular_file(project / "build" / name))
            fs::copy_file(project / "build" / name, output / name);
}
}

int main(int argc, char** argv) try {
    const bool with_calchep = argc > 1 && std::string(argv[argc-1]) == "--with-calchep";
    if (with_calchep) --argc;
    if (argc != 9 && argc != 10) throw std::runtime_error(
        "Usage: hepcat-sm-six-validate CHECKOUT MANIFEST FAMILY NATIVE_PARENT NEW_EXTERNAL_DIR POINTS SEED WORKERS [LEG_COUNT] [--with-calchep]");
    const auto root = fs::canonical(argv[1]);
    const auto output = fs::absolute(argv[5]);
    const std::size_t leg_count = argc == 10 ? number(argv[9]) : 6;
    if (leg_count < 4 || leg_count > 6)
        throw std::runtime_error("Expected four to six all-incoming legs");
    external_options options;
    options.run_madgraph = true;
    options.run_calchep = leg_count <= 5 || with_calchep;
    options.points = number(argv[6]);
    options.seed = number(argv[7]);
    options.workers = number(argv[8]);
    if (options.points < 10000 || options.workers == 0)
        throw std::runtime_error("Specify at least 10000 points and one worker");
    if (!fs::create_directories(output)) throw std::runtime_error("Output directory already exists: " + output.string());
    write_text(output / "status", "INCOMPLETE\n");
    const model sm(root / "models", 1, "SM");
    const auto components = read_family(sm, argv[2], argv[3], argv[4], options.points, leg_count);

    // The reference models include the same light-fermion masses and Higgs couplings as the construction.
    if (options.run_calchep) {
        options.calchep_directory = location("HEPCAT_CALCHEP_DIR", root.parent_path() / "CalcHEP/calchep_3.9.2");
        options.calchep_model_directory = root / "tests/reference-models/calchep";
        options.calchep_model_number = 1;
    }
    options.madgraph_directory = location("HEPCAT_MADGRAPH_DIR", root.parent_path() / "MadGraph");
    options.madgraph_model = (root / "tests/reference-models/madgraph/sm").string();
    options.madgraph_parameter_rules["lamWS"] = 0; // Flavor-diagonal charged currents in the constructive SM.
    options.runtime_directory = root / "source/internal/export";
    options.template_directory = root / "csource/external_templates";
    if (const auto* cmake = std::getenv("HEPCAT_CMAKE")) options.cmake_executable = cmake;
    if (const auto* python = std::getenv("HEPCAT_PYTHON")) options.python_executable = python;
    else {
        std::ifstream launcher(options.madgraph_directory / "bin/mg5_aMC");
        std::string line;
        if (std::getline(launcher, line) && line.rfind("#!/", 0) == 0) {
            fs::path interpreter = line.substr(2);
            if (interpreter.filename().string().rfind("python", 0) == 0 && fs::is_regular_file(interpreter))
                options.python_executable = interpreter.string();
        }
    }
    options.progress = [](const std::string& stage) { std::cout << stage << std::endl; };
    spinas_export_options writer;
    writer.name = "sm" + std::to_string(leg_count);
    writer.spinas_directory = location("HEPCAT_SPINAS_DIR", root.parent_path() / "spinas");
    writer.runtime_directory = options.runtime_directory;
    const auto project = new_project(output);
    write_text(output / "project-path.txt", project.string() + "\n");
    writer.expected_spin_sums = options.expected_spin_sums();
    const auto generated = write_spinas_process(project, sm, components, writer);
    if (!generated.complete_helicities || generated.helicities.size() != components.size())
        throw std::runtime_error("SPINAS export has incomplete helicity coverage");
    write_external_project(generated, sm, options);
    external_report result;
    try {
        result = validate_external_project(generated, options);
    } catch (...) {
        save_reports(project, output);
        throw;
    }
    save_reports(project, output);
    write_text(output / "engine-exits.tsv", "configuration\tcalchep\tmadgraph\n" +
        std::to_string(result.configuration) + "\t" +
        (options.run_calchep ? std::to_string(result.calchep) : "SKIPPED") + "\t" +
        std::to_string(result.madgraph) + "\n");
    if (!result.passed()) throw std::runtime_error("External comparison incomplete. See " + output.string());
    const auto script = root / "tests/SM-6-point/verify-external.py";
    std::vector<std::string> verify{options.python_executable, script.string(), output.string(),
                                    argv[6], argv[7], std::to_string(leg_count)};
    if (with_calchep) verify.emplace_back("--with-calchep");
    if (run_external_command(verify, output / "receipt-check.log") != 0)
        throw std::runtime_error("Invalid external receipt. See " + (output / "receipt-check.log").string());
    fs::remove_all(project);
    write_text(output / "status.tmp", "EXTERNAL_PASS\n");
    fs::rename(output / "status.tmp", output / "status");
    std::cout << "EXTERNAL_PASS " << argv[3] << " at " << options.points << " points" << std::endl;
    return 0;
} catch (const std::exception& error) {
    std::cerr << error.what() << std::endl;
    return 1;
}
