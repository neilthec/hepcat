// Independent CalcHEP spin sum at the frozen physical momenta in OUTDIR.
// Averages and identical-particle factors in this raw value follow CalcHEP.
#include "calchep-runtime.hpp"
#include <array>
#include <filesystem>
#include <iomanip>
#include <sstream>
extern "C" {
#include "n_proc.h"
}
#include <iostream>
#include <set>
int main(int argc, char **argv) try {
  if (argc != 4 && argc != 6)
    throw std::invalid_argument("Usage: reference-ch MODEL_DIR CALCHEP_ROOT "
                                "OUTDIR [NEW_REFERENCE_CACHE unitary|feynman]");
  const bool capture = argc == 6;
  const bool unitary = !capture || std::string(argv[5]) == "unitary";
  if (capture && !unitary && std::string(argv[5]) != "feynman")
    throw std::invalid_argument("unknown CalcHEP gauge");
  if (capture && !std::filesystem::create_directories(argv[4]))
    throw std::invalid_argument("CalcHEP cache already exists");
  nPROCSS = 1;
  const std::string dir = argv[3];
  std::ifstream manifest(dir + "/metadata.tsv"), points(dir + "/points.tsv"),
      marker(dir + "/FROZEN");
  if (!manifest || !points || !marker)
    throw std::runtime_error("missing frozen prediction metadata");
  std::vector<int> pdgs;
  std::array<double, 6> masses;
  std::vector<hepcat_spinas::CalcHEPParameter> inputs;
  std::vector<std::string> mass_names;
  double strong = 1;
  for (std::string line; std::getline(manifest, line);) {
    std::istringstream row(line);
    std::string key;
    row >> key;
    if (key == "leg") {
      std::string label;
      int pdg, spin;
      double mass;
      if (!(row >> label >> pdg >> mass >> spin) ||
          pdgs.size() >= masses.size())
        throw std::runtime_error("invalid external leg");
      masses[pdgs.size()] = mass;
      pdgs.push_back(pdg);
    } else if (key == "input") {
      std::string name;
      double value;
      if (!(row >> name >> value))
        throw std::runtime_error("invalid model parameter");
      inputs.push_back({name, value});
      if (name == "GG")
        strong = value;
    } else if (key == "massinput") {
      std::string name;
      row >> name;
      mass_names.push_back(name);
    }
  }
  if (pdgs.size() != 6)
    throw std::runtime_error("expected six PDGs");
  hepcat_spinas::calchep_detail::CompilerInstallation installation(argv[2]);
  hepcat_spinas::CalcHEPProcess reference(argv[1], 1, pdgs, inputs, strong,
                                          false, {}, 0, mass_names, true,
                                          unitary);
  hepcat_spinas::check_calchep_masses(masses, reference.masses());
  if (capture) {
    namespace fs = std::filesystem;
    const fs::path cache = fs::absolute(argv[4]),
                   workspace = reference.work_directory();
    auto text = reference.process_name();
    std::vector<char> process(text.begin(), text.end());
    process.push_back(0);
    char library[] = "hepcat_validation", empty[] = "";
    numout *code =
        getMEcode(0, unitary ? 1 : 0, process.data(), nullptr, empty, library);
    if (!code)
      throw std::runtime_error("generated CalcHEP matrix disappeared");
    std::ofstream pars(cache / "parameters.csv");
    pars.exceptions(std::ios::failbit | std::ios::badbit);
    pars << "name,hex_value\n" << std::hexfloat;
    for (int i = 1; i <= code->interface->nvar; ++i)
      pars << code->interface->varName[i] << ','
           << static_cast<long double>(code->interface->va[i]) << '\n';
    pars.close();
    const std::string suffix =
        unitary ? "hepcat_validation_u" : "hepcat_validation";
    fs::copy_file(workspace / "aux" / "so_generated" / (suffix + ".so"),
                  cache / "native.so");
    fs::create_directories(cache / "sources");
    for (auto &item : fs::directory_iterator(workspace / "aux" / "results")) {
      auto path = item.path();
      auto ext = path.extension().string();
      if (item.is_regular_file() &&
          (ext == ".c" || ext == ".h" || ext == ".inc"))
        fs::copy_file(path, cache / "sources" / path.filename());
      if (ext == ".o" && !fs::is_regular_file(path.replace_extension(".c")))
        throw std::runtime_error(
            "generated numerical object has no retained C source");
    }
    if (!fs::is_regular_file(cache / "sources" / "sqme.c"))
      throw std::runtime_error("missing generated numerical C");
    std::ofstream inventory(cache / "cache.tsv");
    inventory.exceptions(std::ios::failbit | std::ios::badbit);
    inventory << "suffix\t" << suffix << "\ngauge\t"
              << (unitary ? "unitary" : "feynman") << "\nstrong\t"
              << std::setprecision(17) << strong << '\n';
    for (int pdg : pdgs)
      inventory << "pdg\t" << pdg << '\n';
    inventory.close();
  }
  std::ofstream output(dir + "/ch.tsv");
  output.exceptions(std::ios::failbit | std::ios::badbit);
  output << std::setprecision(17);
  for (std::string line; std::getline(points, line);) {
    std::istringstream row(line);
    std::uint64_t seed;
    row >> seed;
    std::array<std::array<double, 4>, 6> p;
    for (auto &momentum : p)
      for (auto &x : momentum)
        if (!(row >> x) || !std::isfinite(x))
          throw std::runtime_error("invalid frozen phase space");
    output << seed << '\t' << reference.squared_amplitude(p) << '\n';
  }
  output.close();
  return 0;
} catch (const std::exception &e) {
  std::cerr << e.what() << '\n';
  return 1;
}
