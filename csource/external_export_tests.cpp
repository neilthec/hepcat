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
    std::ifstream session_file(tmp / "calchep-session-defaults.dat");
    std::string session{std::istreambuf_iterator<char>(session_file), {}};
    std::ifstream madevent_file(tmp / "madevent-config.json");
    std::string madevent{std::istreambuf_iterator<char>(madevent_file), {}};
    if (session.find("a      | A |") == std::string::npos ||
        session.find("l      | E, e |") == std::string::npos ||
        session.find("j      |") != std::string::npos ||
        session.find("T(a)          | 12") == std::string::npos ||
        session.find("N(a)          | -2.5") == std::string::npos ||
        session.find("J(a,a)        | 0.25") == std::string::npos ||
        madevent.find("\"PhotonIntegrationCuts\"") == std::string::npos ||
        madevent.find("\"BeamEnergy\": 120") == std::string::npos ||
        madevent.find("\"MinPt\": 12") == std::string::npos ||
        madevent.find("\"MaxAbsEta\": 2.5") == std::string::npos ||
        madevent.find("\"MinDeltaR\": 0.25") == std::string::npos)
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
      auto no_preset = o;
      no_preset.photon_cuts.reset();
      write_external_project(project, model(argv[1], 1), no_preset);
      std::ifstream sm_session_file(tmp / "calchep-session-defaults.dat");
      const std::string sm_session{std::istreambuf_iterator<char>(sm_session_file), {}};
      if (sm_session.find("j      | C, D, G, S, U, c, d, s, u |") == std::string::npos ||
          sm_session.find("l      | E, L, M, e, l, m |") == std::string::npos ||
          sm_session.find("#Cuts") != std::string::npos)
        throw std::runtime_error("CalcHEP must seed the model's jet and lepton aliases without imposing cuts");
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
