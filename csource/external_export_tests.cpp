#include "external_export.hpp"
#include "reduce.hpp"
#include <algorithm>
#include <chrono>
#include <fstream>
#include <iostream>
#include <stdexcept>

using namespace hepcat;
namespace fs = std::filesystem;

int main(int argc, char **argv) {
  try {
    if (argc != 3 && argc != 8)
      throw std::invalid_argument(
          "Usage: external_export_test MODEL_DIRECTORY RUNTIME_DIRECTORY "
          "[OUTPUT SPINAS CALCHEP CH_MODELS MADGRAPH]");
    const auto tmp = argc == 8
                         ? fs::path(argv[3])
                         : fs::temp_directory_path() /
                               ("hepcat-native-backend-test-" +
                                std::to_string(std::chrono::steady_clock::now()
                                                   .time_since_epoch()
                                                   .count()));
    model elementary(argv[1], 3), catalog(argv[1], 4);
    const auto me = catalog.particle("e").mass;
    Algebra a(&catalog.algebra());
    std::vector<spinas_component> components;
    for (const auto &v : catalog.vertices())
      if (v.legs.size() == 4 && v.legs[2].find("A.") == 0)
        components.push_back(
            {v.legs, amp_expression(a.format(a.mul({v.factor, v.expression})),
                                    {me, me, "0", "0"})});
    spinas_export_options export_options;
    export_options.runtime_directory = argv[2];
    export_options.overwrite = true;
    export_options.name = "eeAA";
    if (argc == 8)
      export_options.spinas_directory = argv[4];
    auto project =
        write_spinas_process(tmp, catalog, components, export_options);
    external_options o;
    if (o.expected_spin_sums() != 3 * o.points)
      throw std::runtime_error("Count fixed rows, the full MadGraph sum and the CalcHEP sum");
    auto only = o;
    only.run_calchep = false;
    if (only.expected_spin_sums() != 2 * o.points)
      throw std::runtime_error("Unexpected spin workload without CalcHEP");
    only.run_madgraph = false;
    if (only.expected_spin_sums() != 0)
      throw std::runtime_error("Unexpected workload without external engines");
    o.runtime_directory = argv[2];
    o.seed = 927481;
    o.allowed_pdgs = {11, 22};
    o.calchep_directory = argc == 8 ? argv[5] : "calchep";
    o.calchep_model_directory = argc == 8 ? argv[6] : "models";
    o.calchep_model_number = 2;
    o.madgraph_model = "sm-full";
    o.madgraph_directory = argc == 8 ? argv[7] : "madgraph";
    if (const auto *python = std::getenv("MADGRAPH_PYTHON"))
      o.python_executable = python;
    auto too_few = o;
    too_few.points = 9999;
    try {
      write_external_project(project, elementary, too_few);
      throw std::runtime_error("accepted 9999 points");
    } catch (const std::invalid_argument &) {
    }
    o.photon_cuts = photon_integration_cuts{120.0, 12.0, 2.5, 0.25};
    write_external_project(project, elementary, o);
    auto read = [](const fs::path &file) {
      std::ifstream input(file);
      return std::string{std::istreambuf_iterator<char>(input), {}};
    };
    const auto session = read(tmp / "calchep-session-defaults.dat");
    const auto madevent = read(tmp / "madevent-config.json");
    if (session.find("a      | A |") == std::string::npos ||
        session.find("l      | E, e |") == std::string::npos ||
        session.find("j      |") != std::string::npos ||
        session.find("T(a)          | 12") == std::string::npos ||
        session.find("Y(a)          | -2.5") == std::string::npos ||
        session.find("J(a,a)        | 0.25") == std::string::npos ||
        madevent.find("\"IntegrationCuts\"") == std::string::npos ||
        madevent.find("\"BeamEnergy\": 120") == std::string::npos ||
        madevent.find("\"pta\": 12") == std::string::npos ||
        madevent.find("\"etaa\": 2.5") == std::string::npos ||
        madevent.find("\"draa\": 0.25") == std::string::npos)
      throw std::runtime_error("Shared photon settings must reach both numerical backends");
    for (const auto *path :
         {"external.cmake", "calchep-model.inc", "madevent-config.json",
          "calchep-main.cpp", "madgraph-main.cpp"})
      if (!fs::is_regular_file(tmp / path))
        throw std::runtime_error(std::string("Missing ") + path);
    std::ifstream ch(tmp / "calchep-model.inc");
    std::string text{std::istreambuf_iterator<char>(ch), {}};
    if (text.find("denominators.push_back") == std::string::npos)
      throw std::runtime_error("missing sampling channels");
    if (argc == 8) {
      const auto r = validate_external_project(project, o);
      std::cout << "CH " << r.calchep << " " << r.calchep_report << "\nMG "
                << r.madgraph << " " << r.madgraph_report << "\n";
      if (!r.passed())
        return 1;
    } else {
      // MadGraph's binary128 replay also needs the shared spinor chart.
      // Use a fresh directory so a previous CalcHEP export cannot supply it.
      auto mg_only = o;
      mg_only.run_calchep = false;
      mg_only.run_madgraph = true;
      mg_only.calchep_directory.clear();
      mg_only.calchep_model_directory.clear();
      const auto mg = write_spinas_process(tmp / "madgraph-only", catalog, components, export_options);
      write_external_project(mg, elementary, mg_only);
      for (const auto *file : {"madgraph-runtime.py", "calchep_chart.py", "spinas-quad.hpp"}) {
        const auto contents = read(mg.directory / file);
        if (contents.empty() || contents != read(mg_only.runtime_directory / file))
          throw std::runtime_error(std::string("Missing or modified MadGraph replay dependency: ") + file);
      }
      if (fs::exists(mg.directory / "calchep-replay.json"))
        throw std::runtime_error("MadGraph-only validation unexpectedly configured CalcHEP");

      auto no_preset = o;
      no_preset.matched_integration_cuts = false;
      write_external_project(project, model(argv[1], 1), no_preset);
      std::ifstream sm_session_file(tmp / "calchep-session-defaults.dat");
      const std::string sm_session{std::istreambuf_iterator<char>(sm_session_file), {}};
      if (sm_session.find("j      | C, D, G, S, U, c, d, s, u |") == std::string::npos ||
          sm_session.find("l      | E, L, M, e, l, m |") == std::string::npos ||
          sm_session.find("#Cuts") != std::string::npos)
        throw std::runtime_error("CalcHEP must seed the model's jet and lepton aliases without imposing cuts");
      if (read(tmp / "madevent-config.json").find("\"IntegrationCuts\"") != std::string::npos)
        throw std::runtime_error("Opting out must disable matched MadEvent cuts as well");

      // A source-only mixed final state exercises complete defaults, ordinary
      // overrides, massive-pair separation and the per-leg 20 GeV exemption.
      const model sm(argv[1], 1);
      const std::vector<std::string> mixed_legs{"e", "E", "e", "E", "M", "A.+"};
      std::vector<std::string> mixed_masses;
      for (const auto &leg : mixed_legs) mixed_masses.push_back(sm.particle(leg).mass);
      auto other_helicity = mixed_legs;
      other_helicity.back() = "A.-";
      auto mixed = write_spinas_process(tmp / "mixed", sm,
          {{mixed_legs, amp_expression("0", mixed_masses)}, {other_helicity, amp_expression("0", mixed_masses)}},
          export_options);
      auto mixed_options = o;
      mixed_options.photon_cuts.reset();
      mixed_options.allowed_pdgs.clear();
      mixed_options.integration_cuts = {{"ptl", 13}, {"etaa", -1}, {"draa", 0}};
      mixed.mass_defaults[4] = 25; // MadEvent setcuts.f excludes this muon.
      write_external_project(mixed, sm, mixed_options);
      // Keep the model widths available in the numerical session, including
      // the resonant sampling channels. Only the validator disables them.
      const model lower(argv[1], 2, sm.parameter_scope(), 4);
      const std::vector<std::string> pair_legs{"e", "E", "M", "m"};
      const auto pair = write_spinas_process(tmp / "widths", sm,
          {{pair_legs, lower.retrieve_amplitude(pair_legs)}}, export_options);
      auto pair_options = mixed_options;
      pair_options.calchep_model_number = 1;
      write_external_project(pair, sm, pair_options);
      const auto metadata = read(pair.directory / "calchep-model.inc");
      for (const auto *token : {"\"MZ\", \"wZ\", true", "\"MW\", \"wW\", false",
                                "\"Mtp\", \"wt\", false", "\"Mh\", \"wh\", true"})
        if (metadata.find(token) == std::string::npos)
          throw std::runtime_error(std::string("Missing numerical CalcHEP width: ") + token);
      const auto channels = metadata.find("c.denominators.push_back");
      for (const auto *name : {"wZ", "wh"}) {
        const auto input = std::find_if(sm.variables().begin(), sm.variables().end(),
                                        [&](const auto &v) { return v.name == name; });
        const auto slot = std::to_string(input - sm.variables().begin());
        if (input == sm.variables().end() ||
            metadata.find(", " + slot + ", ", channels) == std::string::npos ||
            std::none_of(pair.width_parameters.begin(), pair.width_parameters.end(),
                         [&](auto i) { return pair.parameter_names.at(i) == name &&
                                              pair.parameter_defaults.at(i) > 0; }))
          throw std::runtime_error(std::string("Unbound resonance width: ") + name);
      }
      const auto mixed_session = read(mixed.directory / "calchep-session-defaults.dat");
      const auto mixed_card = read(mixed.directory / "madevent-config.json");
      for (const auto *token : {"lcut   | E, e |", "T(lcut)       | 13", "Y(lcut)", "T(a)",
                                "Udr3_4", "Udr3_6", "Udr4_6"})
        if (mixed_session.find(token) == std::string::npos)
          throw std::runtime_error(std::string("Missing mixed-process CalcHEP setting: ") + token);
      for (const auto *token : {"Udr3_5", "Udr4_5", "Udr5_6", "Y(a)", "T(l)"})
        if (mixed_session.find(token) != std::string::npos)
          throw std::runtime_error(std::string("Unexpected mixed-process CalcHEP cut: ") + token);
      for (const auto *key : {"BeamEnergy", "pta", "ptj", "ptl", "etaa", "etaj", "etal",
                              "draa", "drjj", "drll", "draj", "dral", "drjl"})
        if (mixed_card.find(std::string("\"") + key + "\": ") == std::string::npos)
          throw std::runtime_error(std::string("Missing MadEvent integration key: ") + key);
      if (mixed_card.find("\"BeamEnergy\": 500") == std::string::npos ||
          mixed_card.find("\"ptl\": 13") == std::string::npos ||
          read(mixed.directory / "calchep-replay.json").find("IntegrationCuts") != std::string::npos)
        throw std::runtime_error("Expected matching Monte Carlo settings and independent validation");
      auto threshold = mixed;
      threshold.mass_defaults[0] = 400;
      threshold.mass_defaults[4] = 700;
      write_external_project(threshold, sm, mixed_options);
      if (read(threshold.directory / "madevent-config.json").find("\"BeamEnergy\": 500") == std::string::npos)
        throw std::runtime_error("Keep 500 GeV per beam when unequal-mass production is accessible");
      threshold.mass_defaults[0] = 600;
      write_external_project(threshold, sm, mixed_options);
      if (read(threshold.directory / "madevent-config.json").find("\"BeamEnergy\": 1200") == std::string::npos)
        throw std::runtime_error("Raise the common beam energy when the incoming mass exceeds 500 GeV");
      for (const auto &invalid : std::vector<std::map<std::string,double>>{
               {{"BeamEnergy", 1}}, {{"ptl", -1}}, {{"unknown", 9}}}) {
        mixed_options.integration_cuts = invalid;
        try {
          write_external_project(mixed, sm, mixed_options);
          throw std::runtime_error("Invalid numerical integration settings were accepted");
        } catch (const std::invalid_argument &) {
        }
      }

#if defined(__unix__) || defined(__APPLE__)
      // Some Fortran runtimes exit successfully before the validation report is written.
      const auto build = tmp / "build";
      fs::create_directories(build);
      for (const char* backend : {"calchep", "madgraph"}) {
        const auto validator = build / (project.name + "_validate_" + backend);
        std::ofstream(validator) << "#!/bin/sh\nexit 0\n";
        fs::permissions(validator, fs::perms::owner_exec, fs::perm_options::add);
      }
      o.cmake_executable = "true";
      std::vector<std::string> messages;
      o.progress = [&](const std::string& message) { messages.push_back(message); };
      const auto result = validate_external_project(project, o);
      if (result.configuration != 0 || result.calchep == 0 || result.madgraph == 0 || result.passed())
        throw std::runtime_error("An external program exited without producing its validation results");
      for (const char* backend : {"CalcHEP", "MadGraph"}) {
        const auto prefix = std::string("UNRESOLVED ") + backend;
        if (std::none_of(messages.begin(), messages.end(), [&](const std::string& message) {
              return message.rfind(prefix, 0) == 0;
            }))
          throw std::runtime_error("Missing unresolved validation message for " + std::string(backend));
      }
      // Each fixture returns 17 only after it sees the other numerical process.
      // A serialized launch times out with 18. Neither fixture claims a pass.
      for (const std::string backend : {"calchep", "madgraph"}) {
        const auto other = backend == "calchep" ? "madgraph" : "calchep";
        const auto validator = build / (project.name + "_validate_" + backend);
        std::ofstream(validator) << "#!/bin/sh\ncd \"$(dirname \"$0\")\" || exit 19\n"
          << "touch " << backend << ".started\n"
          << "i=0\nwhile [ \"$i\" -lt 50 ]; do\n"
          << "  [ -f " << other << ".started ] && exit 17\n"
          << "  sleep 0.1\n  i=$((i + 1))\ndone\nexit 18\n";
      }
      o.workers = 2;
      const auto concurrent = validate_external_project(project, o);
      if (concurrent.calchep != 17 || concurrent.madgraph != 17 || concurrent.passed())
        throw std::runtime_error("Two workers must overlap the requested numerical processes");
#endif
      fs::remove_all(tmp);
    }
  } catch (const std::exception &e) {
    std::cerr << e.what() << '\n';
    return 1;
  }
}
