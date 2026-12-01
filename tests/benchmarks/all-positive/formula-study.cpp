// Compare the explicit all-positive conjectures with MadGraph, or replay a saved precision sample.
// Build hepcat-qed-formulas in the native HEPCAT build. Run --help for options.
#include "../../QED-all-positive-replay.hpp"
#include "../../construction-progress.hpp"
#include "external_export.hpp"
#include <chrono>
#include <iostream>
#include <fstream>

namespace fs = std::filesystem;
using namespace hepcat;
namespace {
struct settings {
    fs::path root = fs::current_path(), spinas, output, formula_replay;
    external_options engines;
    std::optional<unsigned> photons;
    std::uint64_t seed = std::chrono::high_resolution_clock::now().time_since_epoch().count();
    bool model_formula_replay=false, summed_formula_replay=false;
};
std::ofstream file(const fs::path& path) {
    std::ofstream stream(path);
    stream.exceptions(std::ios::badbit | std::ios::failbit);
    return stream;
}

std::string json_string(const std::string& value) {
    std::string s = "\"";
    for (char c : value) {
        if (static_cast<unsigned char>(c) < 0x20)
            throw std::invalid_argument("control character in MadGraph path");
        if (c == '"' || c == '\\')
            s += '\\';
        s += c;
    }
    return s + '"';
}
std::string contents(const fs::path& p) {
    std::ifstream in(p);
    if (!in)
        throw std::runtime_error("missing result file " + p.string());
    return {std::istreambuf_iterator<char>(in), {}};
}
void command(std::vector<std::string> args, const fs::path& log) {
    if (run_external_command(args, log) != 0)
        throw std::runtime_error("command failed; see " + log.string());
}
unsigned formula_precision_bits(const std::string& receipt) {
    const std::string key = "\"FormulaPrecisionBits\":";
    const auto pos = receipt.find(key);
    if (pos == receipt.npos)
        throw std::runtime_error("missing source precision in the formula receipt");
    return static_cast<unsigned>(std::stoul(receipt.substr(pos + key.size())));
}
void write_formula_config(const fs::path& config, const external_options& engines, unsigned n,
                          double mass) {
    auto data = file(config);
    data << "{\"MadGraphDirectory\":" << json_string(engines.madgraph_directory.string())
         << ",\"MadGraphModel\":" << json_string(engines.madgraph_model)
         << ",\"AllowedParticlePDGs\":[11,22],\"PhysicalPDGs\":[11,-11";
    for (unsigned i = 0; i < n; ++i)
        data << ",22";
    data << "],\"Masses\":[" << mass << ',' << mass;
    for (unsigned i = 0; i < n; ++i)
        data << ",0";
    data << "],\"Parameters\":[{\"Name\":\"Me\",\"Value\":" << mass
         << "},{\"Name\":\"EE\",\"Value\":0.3333333333333333}],"
         << "\"ParameterMap\":{},\"ParameterRules\":{},\"ZeroWidths\":true,"
            "\"OptimizationLevel\":0,"
         << "\"TimeConstraint\":7200,\"JampSplit\":" << (n >= 7 ? 128 : 0) << "}";
}

void formula_study(const settings& s) {
    std::cout << "\nAll-positive photon formulas\n" << std::flush;
    auto out = s.output / "all-positive";
    fs::create_directories(out);
    auto build = out / "build";
    const auto cmake = s.engines.cmake_executable;
    notebook_output::print_stage("Building the all-positive formula comparison");
    command({cmake, "-S", (s.root / "tests/benchmarks/all-positive").string(), "-B", build.string(),
             "-DCMAKE_BUILD_TYPE=Release", "-DSPINAS_ROOT=" + s.spinas.string()},
            out / "configure.log");
    command({cmake, "--build", build.string(), "--target", "qed-all-positive"}, out / "compile.log");
    notebook_output::print_stage("Running the small-multiplicity formula controls");
    command({(build / "qed-all-positive").string(), "--self-test"}, out / "small-formula-controls.log");
    std::cout << "  PASS small-multiplicity controls\n" << std::flush;
    for (unsigned n = 2; n <= 8; ++n) {
        if (s.photons && n != *s.photons)
            continue;
        std::cout << "Independent MadGraph comparison of both all-positive formulas, N=" << n << '\n'
                  << std::flush;
        auto dir = out / ("N" + std::to_string(n));
        fs::create_directories(dir);
        auto config = dir / "config.json", reference = dir / "madgraph";
        // These mass and charge values match the direct formula studies,
        // which test the relation beyond the constructive catalog.
        double mass = n == 8 ? 1.5 : 1.0;
        write_formula_config(config, s.engines, n, mass);
        notebook_output::print_stage("Generating and compiling the independent MadGraph reference");
        command({s.engines.python_executable,
                 (s.engines.runtime_directory / "madgraph-runtime.py").string(), "--config",
                 config.string(), "--output", reference.string()},
                dir / "madgraph.log");
        auto library = reference / "libhepcat_madgraph.so";
        if (!fs::exists(library))
            library = reference / "libhepcat_madgraph.dylib";
        notebook_output::print_stage("Comparing both formulas with MadGraph at " +
                                     notebook_output::number(s.engines.points) + " phase-space points");
        auto status = run_external_command(
            {(build / "qed-all-positive").string(), "--photons", std::to_string(n), "--points",
             std::to_string(s.engines.points), "--seed", std::to_string(s.seed), "--mass",
             std::to_string(mass), "--control-points", "0", "--output-mode", "outliers", "--reference",
             library.string(), "--output", (dir / "check").string()},
            dir / "comparison.log");
        // Some Fortran runtimes can terminate a caller with STOP 0. Require a
        // fresh, complete numerical receipt as well as the child exit code.
        auto receipt = contents(dir / "check.json");
        for (const auto& token : std::vector<std::string>{
                 "\"Points\":" + std::to_string(s.engines.points) + ",",
                 "\"Photons\":" + std::to_string(n) + ",", "\"Seed\":" + std::to_string(s.seed) + ","})
            if (receipt.find(token) == receipt.npos)
                throw std::runtime_error("incomplete formula comparison at N=" + std::to_string(n));
        bool passed = true;
        std::ostringstream outcome;
        if (status == 1 && receipt.find(R"("Status":"FAIL",)") != receipt.npos) {
            notebook_output::print_stage("Replaying saved formula outliers at 160 bits");
            const model vertices(s.root / "models", 3);
            auto replay = qed_notebook::replay_formulas(vertices, n, dir / "check", s.engines.points,
                                                        mass, 1e-7L, true, true, mpq_class(1, 3),
                                                        formula_precision_bits(receipt));
            auto count = std::to_string(replay.replayed) + ",";
            if (receipt.find("\"Failures\":" + count) == receipt.npos ||
                receipt.find("\"StoredRows\":" + count) == receipt.npos)
                throw std::runtime_error("raw outlier count and precision replay disagree");
            passed = replay.unchanged_failures == 0 && replay.projected_identity_failures == 0;
            outcome << (passed ? "PASS " : "FAIL ") << s.engines.points << " points, "
                    << replay.replayed << " replayed at 160 bits. " << replay.unchanged_failures
                    << " unresolved on original momenta (worst relative MG "
                    << replay.worst_unchanged_mg << "). Separate on-shell projection, "
                    << replay.projected_identity_failures
                    << " failed signed identities (worst relative " << replay.worst_projected_identity
                    << ").\n";
        } else if (status == 0 && receipt.find(R"("Status":"PASS",)") != receipt.npos &&
                   receipt.find(R"("Failures":0,)") != receipt.npos) {
            outcome << "PASS " << s.engines.points << " points at native precision\n";
        } else {
            throw std::runtime_error("failed or incomplete formula comparison: " + dir.string());
        }
        file(dir / "outcome.txt") << outcome.str();
        if (status == 0) {
            std::cout << "    PASS  Both formulas agree with MadGraph at "
                      << notebook_output::number(s.engines.points) << " points.\n";
        } else {
            std::cout << "    " << outcome.str();
        }
        std::cout << "    Formula report    "
                  << (dir / "check.json").lexically_relative(s.output).string() << std::endl;
        if (!passed)
            throw std::runtime_error("formula precision comparison exceeds tolerance: " + dir.string());
        // Formula references can occupy gigabytes at N=8. Keep the config,
        // independent receipt, values, points and logs for this run.
        fs::copy_file(reference / "result.json", dir / "reference.json");
        fs::remove_all(reference);
    }
}

bool replay_archived_formula(const settings& s) {
    const unsigned n = *s.photons;
    const bool model = s.model_formula_replay;
    std::cout << "Replaying saved points at 160 bits from " << s.formula_replay.string() << '\n'
              << std::flush;
    auto result = qed_notebook::replay_formulas(
        hepcat::model(s.root / "models", 3), n, s.formula_replay, s.engines.points,
        model ? 0.0005 : (n == 8 ? 1.5 : 1.0), 1e-7L, true, !s.summed_formula_replay,
        model ? mpq_class(31333, 100000) : mpq_class(1, 3),
        formula_precision_bits(contents(s.formula_replay.string() + ".json")));
    std::cout << "Replayed " << notebook_output::number(result.replayed)
              << " events at 160 bits\n  Original momenta     " << result.unchanged_failures
              << " failures, maximum MG relative difference " << result.worst_unchanged_mg
              << "\n  Projected momenta    " << result.projected_identity_failures
              << " signed identity failures, maximum " << result.worst_projected_identity
              << ", maximum shift " << result.largest_shift << '\n';
    const bool passed = !result.unchanged_failures && !result.projected_identity_failures;
    std::cout << (passed ? "PASS" : "FAIL") << " formula replay\n";
    return passed;
}


} // namespace
int main(int argc, char** argv) try {
    settings s;
    s.engines.points = 100000;
    for (int i=1; i<argc; ++i) {
        std::string key=argv[i];
        if (key=="--help") {
            std::cout << "hepcat-qed-formulas [--photons 2..8] [--points N] [--seed N]"
                         " [--root DIR] [--spinas DIR] [--madgraph DIR] [--python EXE] [--cmake EXE]"
                         " [--output DIR] [--replay-general PREFIX | --replay-model PREFIX | --replay-model-summed PREFIX]\n";
            return 0;
        }
        if (key=="--formulas-only") continue;
        if (++i==argc) throw std::invalid_argument("missing argument for "+key);
        const std::string value=argv[i];
        if (key=="--photons") s.photons=std::stoul(value);
        else if (key=="--points") s.engines.points=std::stoull(value);
        else if (key=="--seed") s.seed=std::stoull(value);
        else if (key=="--root") s.root=fs::absolute(value);
        else if (key=="--output") s.output=fs::absolute(value);
        else if (key=="--spinas") s.spinas=fs::absolute(value);
        else if (key=="--madgraph") s.engines.madgraph_directory=fs::absolute(value);
        else if (key=="--python") s.engines.python_executable=value;
        else if (key=="--cmake") s.engines.cmake_executable=value;
        else if (key=="--replay-general" || key=="--replay-model" || key=="--replay-model-summed") {
            s.formula_replay=fs::absolute(value);
            s.model_formula_replay=key!="--replay-general";
            s.summed_formula_replay=key=="--replay-model-summed";
        } else throw std::invalid_argument("unknown option "+key);
    }
    if ((s.photons && (*s.photons<2 || *s.photons>8)) || !s.engines.points)
        throw std::invalid_argument("Choose two through eight photons and a positive sample size");
    if (!s.formula_replay.empty()) {
        if (!s.photons) throw std::invalid_argument("Specify --photons for a replay");
        return replay_archived_formula(s) ? 0 : 1;
    }
    if (s.spinas.empty()) s.spinas=s.root.parent_path()/"spinas";
    if (s.engines.madgraph_directory.empty()) s.engines.madgraph_directory=s.root.parent_path()/"MadGraph";
    s.engines.madgraph_model="sm-full";
    s.engines.runtime_directory=s.root/"source/internal/export";
    if (s.output.empty()) s.output=s.root/"tests/results/spinas-output";
    s.output/="run-"+std::to_string(s.seed)+"-"+std::to_string(std::chrono::steady_clock::now().time_since_epoch().count());
    formula_study(s);
    return 0;
} catch (const std::exception& error) { std::cerr<<error.what()<<'\n'; return 2; }
