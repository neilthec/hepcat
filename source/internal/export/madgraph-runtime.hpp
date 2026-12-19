// Compare an exported SPINAS process with an independent MadGraph calculation.
// Prepare the selected reference model, evaluate both at shared momenta and
// helicities, and record discrepancies, errors and reproducible run settings.

/*
HEPCAT - High Energy Physics Constructive Amplitude Tool

Copyright (C) 2026 Neil Christensen

This file is part of HEPCAT.

HEPCAT is free software: you can redistribute it and/or modify
it under the terms of the GNU General Public License as published by
the Free Software Foundation, either version 3 of the License, or
(at your option) any later version.

HEPCAT is distributed in the hope that it will be useful,
but WITHOUT ANY WARRANTY; without even the implied warranty of
MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
GNU General Public License for more details.

You should have received a copy of the GNU General Public License
along with HEPCAT.  If not, see <https://www.gnu.org/licenses/>.
*/

#ifndef HEPCAT_MADGRAPH_RUNTIME_HPP
#define HEPCAT_MADGRAPH_RUNTIME_HPP

// Independent MadGraph validation of an exported SPINAS process.
// The reference is generated once in a private workspace. Each massless
// helicity choice is checked on the same physical momenta; massive spins are
// summed independently because the two programs need not use the same basis.

#include "spinas-validation.hpp"
#include <cerrno>
#include <cstring>
#include <cstdlib>
#include <fstream>
#include <iterator>
#include <map>
#include <mutex>
#include <memory>
#include <future>
#include <thread>

#if defined(__unix__) || defined(__APPLE__)
#include <dirent.h>
#include <dlfcn.h>
#include <fcntl.h>
#include <signal.h>
#include <sys/stat.h>
#include <sys/types.h>
#include <sys/wait.h>
#include <unistd.h>
#endif

namespace hepcat_spinas {

struct MadGraphValidationOptions : ValidationOptions {
  // Parallelize native points in disjoint ranges with private model state.
  std::size_t workers = 1;
  // Zero keeps the per-project preparation budget.
  unsigned preparation_timeout_seconds = 0;
  ldouble zero_absolute_tolerance = 1e-22L;
  MadGraphValidationOptions() = default;
  MadGraphValidationOptions(const ValidationOptions& base) : ValidationOptions(base) {}
};

struct MadGraphConfiguration {
  bool available = true;
  std::string reason;
  std::string madgraph_directory;
  std::string model;
  std::string python_executable;
  std::string helper_path;
  std::string fortran_compiler;
  // MadGraph receives incoming particles first. This maps each reference slot
  // to its zero-based leg in the exported SPINAS process.
  std::vector<std::size_t> leg_order;
  std::vector<int> physical_pdgs;
  // User-selected restriction: positive absolute PDGs allowed in the
  // reference process. Empty keeps every particle type in the selected UFO;
  // no particle-content restriction is inferred from the HEPCAT amplitude.
  std::vector<int> allowed_particle_pdgs;
  std::vector<int> spin2;
  bool full_color = false;
  std::vector<int> color_representations;
  // Original leg order: doubled massless helicities, zero for summed massive
  // particles and scalars. The exporter supplies every requested combination.
  std::vector<std::vector<int> > helicities;
  // The exporter identifies these from symbolic zero expressions.
  std::vector<std::vector<int> > exact_zero_helicities;
  std::vector<std::string> parameter_names;
  // Model-declared width roles; validation changes only a private process copy.
  std::vector<std::size_t> width_parameter_indices;
  std::map<std::string, double> parameter_rules;
  std::map<std::string, std::string> parameter_map;
  // Names are model-local; PDG mass roles resolve different reference names.
  std::map<std::string, std::vector<int> > mass_parameter_pdgs;
  // Apply incoming averages and the chosen final-state symmetry convention
  // once, identically on both sides. The MG bridge returns raw |M|^2.
  ldouble normalization = 1;
  unsigned preparation_timeout_seconds = 600;
  // Preserve ordinary validation builds; timing clients can request 1, 2 or 3.
  int optimization_level = 0;
  // Preserve raw data and rerun genuine discrepancies at higher reference precision.
  bool replay_binary128 = false;
  // Independently compare the exported polarization-sum routine with the MG sum.
  bool check_polarization_sum = false;
  bool complete_polarization_sum = false;
  // Native exports can rebuild the same SPINAS algebra on the reference chart.
  std::string spinas_include_directory;
  // Optional extra allowance for compiling the native process in binary128.
  // An explicit per-call preparation limit still applies to every stage.
  unsigned spinas_replay_timeout_seconds = 0;
};

struct MadGraphHelicityReport {
  std::vector<int> helicities;
  ValidationReport report;
  bool expected_exact_zero = false;
  ldouble zero_absolute_tolerance = 0;
};

struct MatchedSpinorPoint {
  std::size_t row, point;
  ldouble original, replay, reference;
};

struct MadGraphValidationReport {
  bool passed = false;
  std::string status = "NOT RUN";
  std::string message;
  std::uint64_t seed = 0;
  std::vector<MadGraphHelicityReport> rows;
  std::string build_log;
  std::string reference_build_json;
  std::string native_precision_report, precision_build_json, unprojected_precision_report;
  double maximum_chart_change = 0;
  std::string reference_chart_report, spinor_build_json;
  std::vector<std::vector<std::size_t>> chart_mismatch_points;
  std::vector<MatchedSpinorPoint> matched_points;
};

inline void write_madgraph_validation_report_json(std::ostream&, const MadGraphValidationReport&);

namespace madgraph_detail {

// The native replay recompiles the generated algebra. Large sources can take
// longer to compile than either MadGraph library. Allow five minutes per
// started MiB, capped at three hours, without reading the source into memory.
inline unsigned spinas_replay_allowance(const std::string& source) {
  std::ifstream input(source.c_str(), std::ios::binary | std::ios::ate);
  const std::streamoff bytes = input.tellg();
  if (bytes <= 0) return 0;
  const auto mib = 1 + (bytes - 1) / (1024 * 1024);
  return 300u * static_cast<unsigned>(std::min<std::streamoff>(mib, 36));
}

// Give the helper time to terminate its compiler group and write diagnostics.
inline unsigned watchdog_limit(unsigned seconds) {
  return seconds > std::numeric_limits<unsigned>::max() - 10 ? seconds : seconds + 10;
}

inline std::string json_string(const std::string& value) {
  std::ostringstream result;
  result << '"';
  for (const unsigned char c : value) {
    switch (c) {
    case '"': result << "\\\""; break;
    case '\\': result << "\\\\"; break;
    case '\n': result << "\\n"; break;
    case '\r': result << "\\r"; break;
    case '\t': result << "\\t"; break;
    default:
      if (c < 32) result << "\\u" << std::hex << std::setw(4)
                         << std::setfill('0') << static_cast<unsigned>(c) << std::dec;
      else result << c;
    }
  }
  result << '"';
  return result.str();
}

inline void json_number(std::ostream& out, ldouble value) {
  if (std::isfinite(value)) out << std::setprecision(std::numeric_limits<ldouble>::max_digits10) << value;
  else out << "null";
}

inline std::string read_text(const std::string& path, std::size_t limit = 131072) {
  std::ifstream input(path.c_str(), std::ios::binary);
  std::string value;
  char buffer[4096];
  while (input && value.size() < limit) {
    input.read(buffer, std::min(sizeof(buffer), limit - value.size()));
    value.append(buffer, static_cast<std::size_t>(input.gcount()));
  }
  return value;
}

inline std::string read_tail(const std::string& path, std::size_t limit = 32768) {
  std::ifstream input(path.c_str(), std::ios::binary);
  if (!input) return "";
  input.seekg(0, std::ios::end);
  const std::streamoff length = input.tellg();
  if (length < 0) return "";
  input.seekg(length > static_cast<std::streamoff>(limit)
    ? length - static_cast<std::streamoff>(limit) : 0);
  return std::string(std::istreambuf_iterator<char>(input), std::istreambuf_iterator<char>());
}

inline std::string preparation_failure_message(const std::string& log, int status) {
  const std::string prefix = "MadGraph reference preparation failed: ";
  const std::size_t position = log.rfind(prefix);
  if (position != std::string::npos) {
    std::string message = log.substr(position + prefix.size());
    const auto last = message.find_last_not_of(" \t\r\n");
    message.erase(last == std::string::npos ? 0 : last + 1);
    if (!message.empty()) return message.size() > 2048 ? message.substr(0, 2048) + "..." : message;
  }
  if (status == 124) return "MadGraph reference preparation exceeded its time limit.";
  if (status == 127 || status == 126)
    return "Could not execute the MadGraph reference helper. Check PythonExecutable and the helper path.";
  return "MadGraph reference preparation failed; inspect BuildLog and ReferenceBuildJSON.";
}

inline std::mutex& reference_mutex() {
  static std::mutex mutex;
  return mutex;
}

#if defined(__unix__) || defined(__APPLE__)
// Only used on the directory returned by mkdtemp. lstat avoids following links
// when deleting the private generated reference process.
inline void remove_tree(const std::string& path) noexcept {
  struct stat info;
  if (lstat(path.c_str(), &info) != 0) return;
  if (!S_ISDIR(info.st_mode)) { unlink(path.c_str()); return; }
  DIR* directory = opendir(path.c_str());
  if (directory) {
    while (struct dirent* entry = readdir(directory)) {
      if (std::strcmp(entry->d_name, ".") && std::strcmp(entry->d_name, ".."))
        remove_tree(path + "/" + entry->d_name);
    }
    closedir(directory);
  }
  rmdir(path.c_str());
}

class Workspace {
public:
  Workspace() {
    const char* temporary = std::getenv("TMPDIR");
    std::string pattern = std::string(temporary && *temporary ? temporary : "/tmp")
                        + "/hepcat-madgraph-XXXXXX";
    std::vector<char> writable(pattern.begin(), pattern.end());
    writable.push_back('\0');
    char* made = mkdtemp(writable.data());
    if (!made) throw std::runtime_error("Could not create a private MadGraph workspace.");
    path_ = made;
  }
  ~Workspace() { remove_tree(path_); }
  const std::string& path() const { return path_; }
  Workspace(const Workspace&) = delete;
  Workspace& operator=(const Workspace&) = delete;
private:
  std::string path_;
};

inline int run_helper(const std::vector<std::string>& arguments,
                      const std::string& log, unsigned timeout_seconds) {
  // Prepare argv before fork, so the child does not allocate C++ memory in
  // a potentially multithreaded caller before exec.
  std::vector<char*> argv;
  for (const auto& value : arguments) argv.push_back(const_cast<char*>(value.c_str()));
  argv.push_back(nullptr);
  const pid_t process = fork();
  if (process < 0) throw std::runtime_error("Could not start the MadGraph reference builder.");
  if (process == 0) {
    setpgid(0, 0);
    const int output = open(log.c_str(), O_WRONLY | O_CREAT | O_TRUNC, 0600);
    if (output < 0) _exit(126);
    dup2(output, STDOUT_FILENO);
    dup2(output, STDERR_FILENO);
    close(output);
    execvp(argv[0], argv.data());
    _exit(127);
  }
  setpgid(process, process);
  const auto started = std::chrono::steady_clock::now();
  int status = 0;
  for (;;) {
    const pid_t result = waitpid(process, &status, WNOHANG);
    if (result == process) break;
    if (result < 0 && errno != EINTR) {
      kill(-process, SIGKILL);
      while (waitpid(process, &status, 0) < 0 && errno == EINTR) {}
      throw std::runtime_error("Could not wait for the MadGraph reference builder.");
    }
    if (std::chrono::steady_clock::now() - started >= std::chrono::seconds(timeout_seconds)) {
      kill(-process, SIGKILL);
      while (waitpid(process, &status, 0) < 0 && errno == EINTR) {}
      return 124;
    }
    std::this_thread::sleep_for(std::chrono::milliseconds(50));
  }
  return WIFEXITED(status) ? WEXITSTATUS(status) : 128 + WTERMSIG(status);
}

class Reference {
public:
  typedef int (*Initialize)();
  typedef void (*Evaluate)(const double*, const int*, double*);
  typedef void (*EvaluateSum)(const double*, double*);
  const std::string& library_path() const { return library_path_; }
  explicit Reference(const std::string& path) : library_path_(path), handle_(nullptr), evaluate_(nullptr), evaluate_sum_(nullptr) {
    handle_ = dlopen(path.c_str(), RTLD_NOW | RTLD_LOCAL);
    if (!handle_) {
      const char* error = dlerror();
      throw std::runtime_error(std::string("Could not load the MadGraph reference: ")
                             + (error ? error : "unknown loader error"));
    }
    Initialize initialize = reinterpret_cast<Initialize>(dlsym(handle_, "hepcat_mg_initialize"));
    evaluate_ = reinterpret_cast<Evaluate>(dlsym(handle_, "hepcat_mg_evaluate"));
    // Optional so older independently compiled references remain usable.
    evaluate_sum_ = reinterpret_cast<EvaluateSum>(dlsym(handle_, "hepcat_mg_evaluate_sum"));
    if (!initialize || !evaluate_) {
      dlclose(handle_); handle_ = nullptr;
      throw std::runtime_error("The MadGraph reference does not provide the expected C interface.");
    }
    if (initialize() != 0) {
      dlclose(handle_); handle_ = nullptr;
      throw std::runtime_error("The MadGraph reference could not initialize its model parameters.");
    }
  }
  ~Reference() {
    if (spinors_) dlclose(spinors_);
    if (handle_) dlclose(handle_);
  }
  void load_spinors(const std::string& path) {
    chart_ = reinterpret_cast<Chart>(dlsym(handle_, "hepcat_mg_chart_point"));
    if (!chart_) throw std::runtime_error("The reference cannot export its binary128 momenta.");
    spinors_ = dlopen(path.c_str(), RTLD_NOW | RTLD_LOCAL);
    if (!spinors_) throw std::runtime_error("Could not load the private SPINAS replay library.");
    spinor_value_ = reinterpret_cast<SpinorValue>(dlsym(spinors_, "hepcat_spinas_chart"));
    spinor_fixed_ = reinterpret_cast<SpinorValue>(dlsym(spinors_, "hepcat_spinas_chart_fixed"));
    if (!spinor_value_) throw std::runtime_error("SPINAS chart replay is unavailable.");
  }
  bool has_fixed_spin_sum() const { return spinor_fixed_ != nullptr; }
  bool has_spinors() const { return spinor_value_ != nullptr; }
  void synchronize_masses(const std::vector<std::size_t>& order,
                          const std::vector<long double>& params) const {
    typedef int (*SetMasses)(const void*);
    typedef int (*Masses)(SetMasses, const std::size_t*, const long double*, std::size_t, std::size_t);
    auto store = reinterpret_cast<SetMasses>(dlsym(handle_, "hepcat_mg_set_masses"));
    auto provide = reinterpret_cast<Masses>(dlsym(spinors_, "hepcat_spinas_masses"));
    if (!store || !provide || provide(store, order.data(), params.data(), params.size(), order.size()))
      throw std::runtime_error("Cannot match binary128 external masses within input rounding.");
  }
  double spinor_value(const double* p, const int* spins, const std::vector<std::size_t>& order,
                      const std::vector<long double>& params) const {
    long double value = 0;
    const auto evaluate = spins && spinor_fixed_ ? spinor_fixed_ : spinor_value_;
    if (!evaluate || evaluate(chart_, p, spins, order.data(), params.data(),
                              params.size(), order.size(), &value))
      throw std::runtime_error("Binary128 SPINAS evaluation failed.");
    return static_cast<double>(value); // Same result boundary as the MadGraph bridge.
  }
  double evaluate(const std::vector<double>& momenta, const std::vector<int>& helicities) const {
    double answer = std::numeric_limits<double>::quiet_NaN();
    evaluate_(momenta.data(), helicities.data(), &answer);
    return answer;
  }
  bool shares_code(const Reference& other) const { return evaluate_ == other.evaluate_; }
  bool has_sum() const { return evaluate_sum_ != nullptr; }
  double maximum_chart_change() const {
    typedef double (*ChartDelta)();
    auto delta = reinterpret_cast<ChartDelta>(dlsym(handle_, "hepcat_mg_chart_delta"));
    if (!delta) throw std::runtime_error("The MadGraph chart replay did not report its input correction.");
    return delta();
  }
  // Raw exhaustive |M|^2 sum; callers apply averages and symmetry factors once.
  double evaluate_sum(const std::vector<double>& momenta) const {
    if (!evaluate_sum_)
      throw std::runtime_error("This MadGraph reference lacks the exhaustive spin-sum interface; rebuild it.");
    double answer = std::numeric_limits<double>::quiet_NaN();
    evaluate_sum_(momenta.data(), &answer);
    return answer;
  }
  Reference(const Reference&) = delete;
  Reference& operator=(const Reference&) = delete;
private:
  std::string library_path_;
  void* handle_;
  Evaluate evaluate_;
  EvaluateSum evaluate_sum_;
  // Keep binary128 inside the two private libraries. The compiler of the
  // calling program need not support the Fortran kind=16 representation.
  typedef void (*Chart)(const double*, void*);
  typedef int (*SpinorValue)(Chart, const double*, const int*, const std::size_t*,
                             const long double*, std::size_t, std::size_t, long double*);
  void* spinors_ = nullptr;
  Chart chart_ = nullptr;
  SpinorValue spinor_value_ = nullptr;
  SpinorValue spinor_fixed_ = nullptr;
};
#endif

template <class Process>
void validate_configuration(const Process& process, const MadGraphConfiguration& config) {
  const std::size_t count = Process::leg_count;
  if (config.full_color && config.color_representations.size() != count)
    throw std::invalid_argument("A certified color process needs one representation per external leg.");
  if (config.leg_order.size() != count || config.physical_pdgs.size() != count
      || config.spin2.size() != count || config.helicities.empty()
      || config.parameter_names.size() != process.get_parameters().size())
    throw std::invalid_argument("MadGraph process metadata has inconsistent dimensions.");
  std::vector<bool> seen(count, false);
  for (const auto leg : config.leg_order) {
    if (leg >= count || seen[leg]) throw std::invalid_argument("Invalid MadGraph external-leg order.");
    seen[leg] = true;
  }
  if (!config.allowed_particle_pdgs.empty()) {
    for (const int pdg : config.allowed_particle_pdgs)
      if (pdg <= 0) throw std::invalid_argument("Allowed particle types must use positive absolute PDGs.");
    for (const int pdg : config.physical_pdgs) {
      if (pdg == std::numeric_limits<int>::min())
        throw std::invalid_argument("An external particle has an invalid PDG identifier.");
      const int absolute_pdg = pdg < 0 ? -pdg : pdg;
      if (std::find(config.allowed_particle_pdgs.begin(), config.allowed_particle_pdgs.end(), absolute_pdg)
          == config.allowed_particle_pdgs.end())
        throw std::invalid_argument("An external particle is absent from the allowed reference theory.");
    }
  }
  const auto incoming = Process::incoming_legs();
  if (count < 2 || config.leg_order[0] != incoming[0] || config.leg_order[1] != incoming[1])
    throw std::invalid_argument("MadGraph must receive the declared incoming legs first and in order.");
  if (config.optimization_level < 0 || config.optimization_level > 3)
    throw std::invalid_argument("The MadGraph optimization level must be from zero through three.");
  if (!std::isfinite(config.normalization) || config.normalization <= 0)
    throw std::invalid_argument("The common MadGraph validation normalization must be finite and positive.");
  if (config.python_executable.empty() || config.helper_path.empty()
      || config.madgraph_directory.empty() || config.model.empty()
      || !config.preparation_timeout_seconds)
    throw std::invalid_argument("MadGraph validation needs its installation, model, Python and reference helper.");
  for (const auto& zero : config.exact_zero_helicities) {
    if (std::find(config.helicities.begin(), config.helicities.end(), zero) == config.helicities.end())
      throw std::invalid_argument("A symbolic zero helicity is absent from the exported family.");
  }
  auto unique_helicities = config.helicities;
  std::sort(unique_helicities.begin(), unique_helicities.end());
  if (std::adjacent_find(unique_helicities.begin(), unique_helicities.end()) != unique_helicities.end())
    throw std::invalid_argument("Repeated MadGraph helicity assignment.");
  for (const auto& row : config.helicities) {
    if (row.size() != count) throw std::invalid_argument("A MadGraph helicity row has the wrong length.");
    for (std::size_t leg = 0; leg < count; ++leg) {
      const int spin = config.spin2[leg];
      if (spin < 0 || spin > 2)
        throw std::invalid_argument("MadGraph validation currently supports scalar, spin-1/2 and spin-1 external states.");
      const bool summed = process.masses()[leg] > 0 || spin == 0;
      if ((summed && row[leg] != 0) || (!summed && row[leg] != spin && row[leg] != -spin))
        throw std::invalid_argument("A helicity row must fix each massless spin and leave massive spins summed.");
    }
  }
}

// Generated processes support disabling all propagator widths, including
// literal and compound width expressions. Legacy custom test processes without
// width roles need no mutation; declared roles require the complete interface.
template <class Process>
auto prepare_zero_width_validation(Process& process,
    const std::vector<std::size_t>& indices, int)
    -> decltype(process.set_widths_enabled(false),
                process.set_parameters(process.get_parameters()), void()) {
  auto parameters = process.get_parameters();
  for (const auto index : indices) {
    if (index >= parameters.size())
      throw std::invalid_argument("A validation width parameter index is out of range.");
    parameters[index] = cdouble(0, 0);
  }
  if (!indices.empty()) process.set_parameters(parameters);
  process.set_widths_enabled(false);
}
template <class Process>
void prepare_zero_width_validation(Process&,
    const std::vector<std::size_t>& indices, long) {
  if (!indices.empty())
    throw std::invalid_argument("Re-export this process to validate with zero widths.");
}

template <class Process>
void write_configuration(const std::string& path, const Process& process,
                         const MadGraphConfiguration& config, unsigned preparation_timeout = 0) {
  std::ofstream out(path.c_str());
  if (!out) throw std::runtime_error("Could not write the private MadGraph model configuration.");
  out << "{\n\"ZeroWidths\":true,\n\"MadGraphDirectory\":" << json_string(config.madgraph_directory)
      << ",\n\"MadGraphModel\":" << json_string(config.model) << ",\n\"PhysicalPDGs\":[";
  for (std::size_t i = 0; i < config.physical_pdgs.size(); ++i) {
    if (i) out << ',';
    out << config.physical_pdgs[i];
  }
  out << "],\n\"FullColor\":" << (config.full_color ? "true" : "false")
      << ",\n\"ColorRepresentations\":[";
  if (config.full_color) for (std::size_t i = 0; i < config.leg_order.size(); ++i) {
    if (i) out << ',';
    out << config.color_representations.at(config.leg_order[i]);
  }
  out << "],\n\"Masses\":[";
  for (std::size_t i = 0; i < config.leg_order.size(); ++i) {
    if (i) out << ',';
    json_number(out, process.masses()[config.leg_order[i]]);
  }
  out << "],\n\"Parameters\":[";
  const auto& parameters = process.get_parameters();
  for (std::size_t i = 0; i < parameters.size(); ++i) {
    const ldouble real = std::real(parameters[i]);
    if (!std::isfinite(real) || std::imag(parameters[i]) != 0)
      throw std::invalid_argument("MadGraph model matching currently requires finite real exported parameters.");
    if (i) out << ',';
    out << "{\"Name\":" << json_string(config.parameter_names[i]) << ",\"Value\":";
    json_number(out, real); out << '}';
  }
  out << "],\n\"ParameterRules\":{";
  bool first = true;
  for (const auto& rule : config.parameter_rules) {
    if (!std::isfinite(rule.second)) throw std::invalid_argument("A MadGraph parameter override is not finite.");
    if (!first) out << ',';
    first = false;
    out << json_string(rule.first) << ':'; json_number(out, rule.second);
  }
  out << "},\n\"ParameterMap\":{";
  first = true;
  for (const auto& mapping : config.parameter_map) {
    if (!first) out << ',';
    first = false;
    out << json_string(mapping.first) << ':' << json_string(mapping.second);
  }
  out << "},\n\"MassParameterPDGs\":{";
  first = true;
  for (const auto& role : config.mass_parameter_pdgs) {
    if (!first) out << ',';
    first = false;
    out << json_string(role.first) << ":[";
    for (std::size_t i = 0; i < role.second.size(); ++i) {
      if (i) out << ',';
      out << role.second[i];
    }
    out << ']';
  }
  out << '}';
  if (!config.allowed_particle_pdgs.empty()) {
    out << ",\n\"AllowedParticlePDGs\":[";
    for (std::size_t i = 0; i < config.allowed_particle_pdgs.size(); ++i) {
      if (i) out << ',';
      out << config.allowed_particle_pdgs[i];
    }
    out << ']';
  }
  if (!config.fortran_compiler.empty())
    out << ",\n\"FortranCompiler\":" << json_string(config.fortran_compiler);
  out << ",\n\"OptimizationLevel\":" << config.optimization_level;
  out << ",\n\"TimeConstraint\":"
      << (preparation_timeout ? preparation_timeout : config.preparation_timeout_seconds)
      << "\n}\n";
  if (!out) throw std::runtime_error("Writing the private MadGraph configuration failed.");
}

// The integer labels enumerate each basis completely. They are never compared
// state by state across programs for massive particles.
template <class Process, class Evaluator>
ldouble sum_massive_spins(const Process& process, const MadGraphConfiguration& config,
                          typename Process::Spins& spins, std::size_t leg, Evaluator evaluate) {
  if (leg == Process::leg_count) return evaluate(spins);
  const int spin = config.spin2[leg];
  if (process.masses()[leg] == 0 || spin == 0)
    return sum_massive_spins(process, config, spins, leg + 1, evaluate);
  ldouble result = 0;
  for (int state = -spin; state <= spin; state += 2) {
    spins[leg] = state;
    result += sum_massive_spins(process, config, spins, leg + 1, evaluate);
  }
  return result;
}

// Native SPINAS vector labels follow the supplied all-ingoing spinor formula.
// HELAS conjugates an outgoing vector wavefunction, so its massless outgoing
// label is the opposite one. Incoming vectors and already-crossed fermion
// states retain their sign. Massive vector spins are summed, not identified
// individually across the two spin bases.
inline int madgraph_helicity(int doubled, int spin2,
                            bool incoming = true, bool massless = true) {
  const int helicity = spin2 == 2 ? doubled / 2 : doubled;
  return !incoming && massless && spin2 == 2 ? -helicity : helicity;
}

// A certified colored process contracts its complete color basis coherently.
// Existing colorless and user-written processes retain their ordinary amp.
template <class Process>
auto polarization_sum(Process& process, int) -> decltype(process.amp2()) {
  return process.amp2();
}
template <class Process>
ldouble polarization_sum(Process&, long) {
  throw std::logic_error("The exported process has no polarization-summed amp2().");
}

template <class Process>
auto squared_amplitude(Process& process, const typename Process::Spins& spins, int)
    -> decltype(process.color_spin_sum(spins)) { return process.color_spin_sum(spins); }
template <class Process>
auto squared_amplitude(Process& process, const typename Process::Spins& spins, long)
    -> decltype(process.amp_squared(spins)) { return process.amp_squared(spins); }
template <class Process>
auto squared_amplitude(Process& process, const typename Process::Spins& spins, ...)
    -> decltype(std::norm(process.amp(spins))) { return std::norm(process.amp(spins)); }

// A row fixes the massless helicities only. Keep the raw spin and color
// sum here so that the comparison applies its normalization exactly once.
template <class Process>
auto fixed_helicity_spin_sum(Process& process, const MadGraphConfiguration&,
                             const typename Process::Spins& fixed, int)
    -> decltype(process.fixed_helicity_spin_sum(fixed)) {
  return process.fixed_helicity_spin_sum(fixed);
}

// Readable exports, older projects and unsupported spin structures.
template <class Process>
ldouble fixed_helicity_spin_sum(Process& process, const MadGraphConfiguration& config,
                                typename Process::Spins spins, long) {
  return sum_massive_spins(process, config, spins, 0,
      [&](const typename Process::Spins& state) { return squared_amplitude(process, state, 0); });
}

// Merge ranges in seed order so the first failure, its momenta, the distinct
// diagnostics and both maxima agree with an unsplit comparison.
inline void append_range(ValidationReport& into, const ValidationReport& from) {
  into.generated_points += from.generated_points;
  into.compared_points += from.compared_points;
  into.evaluation_errors += from.evaluation_errors;
  into.mismatches += from.mismatches;
  into.maximum_absolute_error = std::max(into.maximum_absolute_error, from.maximum_absolute_error);
  into.maximum_relative_error = std::max(into.maximum_relative_error, from.maximum_relative_error);
  if (!into.has_first_failure && from.has_first_failure) {
    into.first_failure = from.first_failure;
    into.has_first_failure = true;
  }
  for (const auto& message : from.errors) detail::validation_record_error(into, message);
}

#if defined(__unix__) || defined(__APPLE__)
// A second dlopen of the same file can alias mutable Fortran data. Load a
// private copy instead, and check that the loader really did separate them.
inline std::unique_ptr<Reference> private_reference(const std::string& library, std::size_t worker) {
  const auto suffix = library.find_last_of('.');
  const auto file = library.substr(0, suffix) + "-" + std::to_string(worker) + library.substr(suffix);
  std::ifstream in(library, std::ios::binary);
  std::ofstream out(file, std::ios::binary);
  out << in.rdbuf();
  out.close();
  if (!out || in.bad()) throw std::runtime_error("Could not copy the private MadGraph library.");
  return std::unique_ptr<Reference>(new Reference(file));
}
#endif

} // namespace madgraph_detail

template <class Process>
MadGraphValidationReport validate_madgraph(
    Process& original_process, const MadGraphConfiguration& config,
    const MadGraphValidationOptions& options = MadGraphValidationOptions(), std::ostream* progress = nullptr) {
  MadGraphValidationReport result;
  result.seed = options.seed;
  if (!config.available) {
    result.status = "UNAVAILABLE";
    result.message = config.reason.empty() ? "MadGraph validation is unavailable for this export." : config.reason;
    return result;
  }
#if defined(__unix__) || defined(__APPLE__)
  // Serialize callers and all Fortran initialization. Within this validation
  // each native worker gets a separate load image and private COMMON blocks.
  std::lock_guard<std::mutex> guard(madgraph_detail::reference_mutex());
  try {
    Process process(original_process);
    madgraph_detail::prepare_zero_width_validation(process, config.width_parameter_indices, 0);
    madgraph_detail::validate_configuration(process, config);
    if (!options.points || !std::isfinite(options.relative_tolerance) || options.relative_tolerance < 0
        || !std::isfinite(options.absolute_tolerance) || options.absolute_tolerance < 0
        || !std::isfinite(options.zero_absolute_tolerance) || options.zero_absolute_tolerance < 0)
      throw std::invalid_argument("Validation needs a positive point count and finite nonnegative tolerances.");
    if (!options.workers || options.point_offset > std::numeric_limits<std::size_t>::max() - options.points)
      throw std::invalid_argument("Invalid MadGraph worker count or point range.");
    const auto energy = detail::validation_energy_range(process.masses(), Process::incoming_legs(), options);
    if (progress) *progress << "Preparing independent MadGraph reference...\n" << std::flush;
    madgraph_detail::Workspace workspace;
    const std::string configuration = workspace.path() + "/configuration.json";
    const std::string output = workspace.path() + "/reference";
    const std::string log = workspace.path() + "/preparation.log";
    const unsigned preparation_budget = options.preparation_timeout_seconds
      ? options.preparation_timeout_seconds : config.preparation_timeout_seconds;
    madgraph_detail::write_configuration(configuration, process, config, preparation_budget);
    const unsigned watchdog_budget = madgraph_detail::watchdog_limit(preparation_budget);
    const int status = madgraph_detail::run_helper(
      {config.python_executable, config.helper_path, "--config", configuration, "--output", output},
      log, watchdog_budget);
    result.build_log = madgraph_detail::read_tail(log, 131072);
    result.reference_build_json = madgraph_detail::read_text(output + "/result.json");
    if (status != 0) {
      const std::string message = madgraph_detail::preparation_failure_message(result.build_log, status);
      // Preserve actual tool diagnostics before the private reference is removed.
      for (const std::string step : {"model.log", "generate.log", "build.log", "initialize.log", "exception.log"}) {
        const std::string text = madgraph_detail::read_tail(output + "/" + step);
        if (!text.empty()) result.build_log += "\n[" + step + "]\n" + text;
      }
      throw std::runtime_error(message);
    }
#ifdef __APPLE__
    const std::string library = output + "/libhepcat_madgraph.dylib";
#else
    const std::string library = output + "/libhepcat_madgraph.so";
#endif
    const auto masses = process.masses();
    const bool massless = std::all_of(masses.begin(), masses.end(), [](ldouble m) { return m == 0; });
    // Each fixed helicity and the exhaustive MG sum have independent targets.
    // Their native outliers can be replayed individually for any external masses.
    // A sum assembled from selected helicities needs all contributions together.
    const bool selective = config.replay_binary128 &&
        (!config.check_polarization_sum || config.complete_polarization_sum);
    // A matched replay needs an independent reference for each row.
    // Preserve the original massless two-body policy for exact zeros.
    const bool replay_nonzero = massless ? Process::leg_count > 4 :
        selective && !config.spinas_include_directory.empty();
    std::vector<std::vector<std::size_t>> native_outliers(config.helicities.size() + 1);
    std::vector<std::vector<std::size_t>> chart_outliers(native_outliers.size());
    std::vector<long double> spinor_parameters;
    madgraph_detail::Reference native(library);
    const auto fixed_rows = config.helicities.size();
    const auto count = fixed_rows + (config.check_polarization_sum ? 1 : 0);
    const bool selected_sum = config.check_polarization_sum && !config.complete_polarization_sum;
    std::vector<ValidationOptions> thresholds(count, options);
    std::vector<typename Process::Spins> spins(fixed_rows);
    result.rows.resize(count);
    bool all_zero = true;
    for (std::size_t r = 0; r < count; ++r) {
      auto& row = result.rows[r];
      if (r < fixed_rows) {
        row.helicities = config.helicities[r];
        std::copy(row.helicities.begin(), row.helicities.end(), spins[r].begin());
        row.expected_exact_zero = std::find(config.exact_zero_helicities.begin(),
          config.exact_zero_helicities.end(), row.helicities) != config.exact_zero_helicities.end();
        all_zero = all_zero && row.expected_exact_zero;
      } else {
        row.expected_exact_zero = all_zero;
      }
      if (row.expected_exact_zero) {
        row.zero_absolute_tolerance = options.zero_absolute_tolerance;
        thresholds[r].absolute_tolerance = row.zero_absolute_tolerance;
        thresholds[r].relative_tolerance = 0;
      }
      row.report.seed = options.seed;
      row.report.requested_points = options.points;
      row.report.minimum_center_of_mass_energy = energy[0];
      row.report.maximum_center_of_mass_energy = energy[1];
    }

    // Precompute the crossing and spin labels once. Keep the original nested
    // spin summation order, even when the full table would be too large.
    auto map_state = [&](const typename Process::Spins& state, std::vector<int>& labels) {
      for (std::size_t slot = 0; slot < Process::leg_count; ++slot) {
        const auto leg = config.leg_order[slot];
        labels[slot] = madgraph_detail::madgraph_helicity(state[leg], config.spin2[leg],
            slot < Process::incoming_legs().size(), masses[leg] == 0);
      }
    };
    std::size_t capacity = (8u << 20) / (sizeof(std::vector<int>) + sizeof(int) * Process::leg_count);
    for (std::size_t leg = 0; leg < Process::leg_count; ++leg)
      if (masses[leg] != 0) capacity /= 1u + config.spin2[leg];
    std::vector<std::vector<std::vector<int>>> tables(fixed_rows);
    if (fixed_rows <= capacity) {
      for (std::size_t r = 0; r < fixed_rows; ++r) {
        auto state = spins[r];
        madgraph_detail::sum_massive_spins(process, config, state, 0,
            [&](const typename Process::Spins& s) {
              tables[r].emplace_back(std::size_t(Process::leg_count));
              map_state(s, tables[r].back());
              return ldouble(0);
            });
      }
    }

    std::vector<ValidationReport> accepted(count);
    auto compare_reference = [&](madgraph_detail::Reference& reference, bool chart_replay, bool matched) {
      if (config.check_polarization_sum && !selected_sum && !reference.has_sum())
        throw std::runtime_error("Rebuild the MadGraph reference with its exhaustive spin-sum interface.");
      const bool first = &reference == &native;
      const bool sparse = selective && !first;
      // Selective replay regenerates the same stream but evaluates only the
      // native mismatches, retaining all accepted counts and maxima.
      std::vector<bool> skip(count);
      for (std::size_t r = 0; r < count; ++r) {
        auto& row = result.rows[r];
        skip[r] = (sparse && row.report.passed) ||
                  (chart_replay && !replay_nonzero && !row.expected_exact_zero);
        if (skip[r]) continue;
        ValidationReport clean;
        clean.seed = options.seed;
        clean.requested_points = options.points;
        clean.minimum_center_of_mass_energy = energy[0];
        clean.maximum_center_of_mass_energy = energy[1];
        if (sparse) madgraph_detail::append_range(clean, accepted[r]);
        row.report = clean;
      }
      std::vector<std::unique_ptr<madgraph_detail::Reference>> copies;
      // Each range needs a private copy of the current Fortran library,
      // including its chart state. The SPINAS bridge creates a new process
      // per call and takes the range's chart as an explicit argument.
      auto requested = std::min(std::min(options.workers, options.points), std::size_t(64));
      if (sparse) {
        std::size_t remaining = 0;
        for (std::size_t r = 0; r < count && remaining < requested; ++r)
          if (!skip[r]) remaining += native_outliers[r].size();
        requested = std::min(requested, remaining);
      }
      for (std::size_t w = 1; w < requested; ++w) {
        auto next = madgraph_detail::private_reference(reference.library_path(), matched ? 64 + w : w);
        bool shared = next->shares_code(reference);
        for (const auto& other : copies) shared = shared || next->shares_code(*other);
        if (shared) break;
        if (chart_replay && reference.has_spinors()) {
          next->load_spinors(output + "/precision/spinas/spinors.so");
          if (!massless) next->synchronize_masses(config.leg_order, spinor_parameters);
        }
        copies.push_back(std::move(next));
      }
      const auto workers = 1 + copies.size();
      if (progress) *progress << "Checking " << fixed_rows << " helicity rows using "
                              << workers << " phase-space range(s).\n" << std::flush;
      struct Range {
        std::vector<ValidationReport> reports, successes;
        std::vector<std::vector<std::size_t>> mismatches;
        std::vector<MatchedSpinorPoint> matched_points;
        explicit Range(std::size_t n) : reports(n), successes(n), mismatches(n) {}
      };
      auto run = [&](std::size_t w, std::size_t begin, std::size_t end, std::mt19937_64 engine) {
        Range part(count);
        auto& evaluator = w ? *copies[w - 1] : reference;
        std::unique_ptr<Process> local;
        if (w) local.reset(new Process(original_process));
        if (local) madgraph_detail::prepare_zero_width_validation(*local, config.width_parameter_indices, 0);
        Process& proc = w ? *local : process;
        std::vector<double> physical(4 * Process::leg_count);
        std::vector<int> labels(Process::leg_count);
        std::vector<std::size_t> cursor(count);
        if (sparse && begin) {
          for (std::size_t r = 0; r < count; ++r) {
            const auto& indices = native_outliers[r];
            cursor[r] = std::lower_bound(indices.begin(), indices.end(), begin) - indices.begin();
          }
        }
        // On the last pass, repeat only the rows still in disagreement. The
        // native generator reproduces all momenta, including any range offset.
        // Replace the spinor evaluation only at a recorded chart discrepancy.
        auto spinor_at = [&](std::size_t row, const Momenta<Process::leg_count>& point, const int* spins,
                             std::size_t index, ldouble original) -> ldouble {
          if (!matched || !std::isfinite(original) || original < 0) return original;
          const auto& indices = chart_outliers.at(row);
          if (!std::binary_search(indices.begin(), indices.end(), index)) return original;
          if (!std::binary_search(native_outliers[row].begin(), native_outliers[row].end(), index))
            throw std::runtime_error("Chart replay lost the reference input.");
          std::array<double, 4 * Process::leg_count> p{};
          for (std::size_t slot=0; slot<Process::leg_count; ++slot)
            for (std::size_t mu=0; mu<4; ++mu)
              p[4*slot+mu] = static_cast<double>(point[config.leg_order[slot]][mu]);
          // A zero in a massive helicity slot represents the entire spin basis.
          // A current replay library can sum that basis at binary128 precision
          // with one momentum setup. Older libraries take individual states.
          auto evaluate = [&](const int* state) {
            return evaluator.spinor_value(p.data(), state, config.leg_order, spinor_parameters);
          };
          ldouble squared;
          if (spins && !evaluator.has_fixed_spin_sum()) {
            typename Process::Spins states{};
            std::copy_n(spins, Process::leg_count, states.begin());
            squared = madgraph_detail::sum_massive_spins(
                proc, config, states, 0, [&](const typename Process::Spins& state) {
                  return evaluate(state.data());
                });
          } else {
            squared = evaluate(spins);
          }
          const ldouble value = config.normalization * squared;
          part.matched_points.push_back({row, options.point_offset + index + 1, original,
                                            value, std::numeric_limits<ldouble>::quiet_NaN()});
          return value;
        };
        auto record_reference = [&](std::size_t row, std::size_t index, ldouble value) {
          if (matched && !part.matched_points.empty()) {
            auto& saved = part.matched_points.back();
            if (saved.row == row && saved.point == options.point_offset + index + 1)
              saved.reference = value;
          }
          return value;
        };

        for (std::size_t index = begin; index < end; ++index) {
          Momenta<Process::leg_count> point{};
          std::string point_error;
          try {
            point = make_random_validation_momenta(masses, Process::incoming_legs(), engine, options);
          } catch (const std::exception& e) {
            point_error = std::string("Random kinematics: ") + e.what();
          } catch (...) {
            point_error = "Random kinematics raised an unknown exception.";
          }
          bool ready = false;
          ldouble total = 0;
          for (std::size_t r = 0; r < count; ++r) {
            if (skip[r]) continue;
            if (sparse) {
              const auto& indices = native_outliers[r];
              if (cursor[r] == indices.size() || indices[cursor[r]] != index) continue;
              ++cursor[r];
            }
            if (!ready) {
              for (std::size_t slot = 0; slot < Process::leg_count; ++slot)
                for (std::size_t mu = 0; mu < 4; ++mu)
                  physical[4 * slot + mu] = static_cast<double>(point[config.leg_order[slot]][mu]);
            }
            const bool zero = result.rows[r].expected_exact_zero;
            detail::validation_compare_point(part.reports[r], index, point, point_error,
              [&](const Momenta<Process::leg_count>& p) {
                if (!ready) {
                  proc.set_momenta(p);
                  ready = true;
                }
                if (r == fixed_rows) {
                  const auto value = madgraph_detail::polarization_sum(proc, 0);
                  if (zero && value != 0)
                    throw std::runtime_error("An exported symbolic zero has a nonzero polarization sum.");
                  return spinor_at(r, p, nullptr, index, value);
                }
                const auto squared = madgraph_detail::fixed_helicity_spin_sum(proc, config, spins[r], 0);
                if (zero && squared != 0)
                  throw std::runtime_error("An exported symbolic zero evaluated to a nonzero squared amplitude.");
                return spinor_at(r, p, spins[r].data(), index, config.normalization * squared);
              },
              [&](const Momenta<Process::leg_count>&) {
                if (r == fixed_rows) {
                  // A complete family always tests the independent MG NHEL table.
                  if (selected_sum) return total;
                  return record_reference(r, index, config.normalization *
                      static_cast<ldouble>(evaluator.evaluate_sum(physical)));
                }
                auto state = spins[r];
                std::size_t entry = 0;
                const auto sector = config.normalization * madgraph_detail::sum_massive_spins(
                    proc, config, state, 0, [&](const typename Process::Spins& s) {
                      if (tables[r].empty()) map_state(s, labels);
                      return static_cast<ldouble>(evaluator.evaluate(physical,
                          tables[r].empty() ? labels : tables[r][entry++]));
                    });
                if (selected_sum) total += sector;
                return record_reference(r, index, sector);
              }, thresholds[r], (selective && (first || (chart_replay && !matched)))
                ? &part.mismatches[r] : nullptr, first && selective ? &part.successes[r] : nullptr);
          }
          if (progress && !w && options.progress_every &&
              ((index + 1) % options.progress_every == 0 || index + 1 == end))
            *progress << "First range: " << index + 1 << '/' << end << " points.\n" << std::flush;
        }
        return part;
      };

      // Hand each worker the serial RNG state at its boundary. Reproducing
      // the prefix once handles variable-length draws without storing points.
      std::mt19937_64 engine(options.seed);
      auto advance = [&](std::size_t n) {
        for (std::size_t i = 0; i < n; ++i) {
          try { make_random_validation_momenta(masses, Process::incoming_legs(), engine, options); }
          catch (...) { /* The worker owning this draw records the error. */ }
        }
      };
      advance(options.point_offset);
      std::vector<std::future<Range>> ranges;
      for (std::size_t w = 0, begin = 0; w < workers; ++w) {
        const auto n = options.points / workers + (w < options.points % workers);
        const auto policy = workers == 1 ? std::launch::deferred : std::launch::async;
        ranges.push_back(std::async(policy, run, w, begin, begin + n, engine));
        if (w + 1 < workers) advance(n);
        begin += n;
      }
      for (auto& future : ranges) {
        auto part = future.get();
        result.matched_points.insert(result.matched_points.end(), part.matched_points.begin(), part.matched_points.end());
        for (std::size_t r = 0; r < count; ++r) {
          if (skip[r]) continue;
          madgraph_detail::append_range(result.rows[r].report, part.reports[r]);
          if (first && selective) madgraph_detail::append_range(accepted[r], part.successes[r]);
          if (matched) continue; // Other ranges still read the immutable chart outliers.
          auto& dest = first ? native_outliers[r] : chart_outliers[r];
          dest.insert(dest.end(), part.mismatches[r].begin(), part.mismatches[r].end());
        }
      }
      if (matched)
        std::sort(result.matched_points.begin(), result.matched_points.end(),
            [](const MatchedSpinorPoint& a, const MatchedSpinorPoint& b) {
              return a.row != b.row ? a.row < b.row : a.point < b.point;
            });
      for (std::size_t r = 0; r < count; ++r)
        if (!skip[r]) detail::validation_finish(result.rows[r].report, thresholds[r]);
      // A selected sum depends on the success of the fixed rows. Keep an
      // independent exhaustive result (including its own failures) intact.
      if (selected_sum &&
          std::any_of(result.rows.begin(), result.rows.begin() + fixed_rows, [&](const MadGraphHelicityReport& row) {
            return row.report.compared_points != options.points;
          }))
        result.rows.back().report = failed_validation(options, "A MadGraph helicity sum has missing input points.");
      result.passed = !result.rows.empty();
      bool errors = false;
      for (const auto& row : result.rows) {
        result.passed = result.passed && row.report.passed;
        errors = errors || row.report.status == "ERROR";
      }
      result.status = result.passed ? "PASS" : (errors ? "ERROR" : "FAIL");
      if (chart_replay) {
        result.maximum_chart_change = std::max(result.maximum_chart_change, reference.maximum_chart_change());
        for (const auto& copy : copies)
          result.maximum_chart_change = std::max(result.maximum_chart_change, copy->maximum_chart_change());
      }
      result.message = result.passed ? (config.check_polarization_sum ?
        "Every requested helicity and the polarization sum agree." :
        "Every requested massless-helicity comparison agrees.")
        : "At least one requested helicity comparison did not pass; inspect its first failing point.";
    };
    compare_reference(native, false, false);
    if (config.replay_binary128 && result.status == "FAIL") {
      std::ostringstream raw;
      write_madgraph_validation_report_json(raw, result);
      result.native_precision_report = raw.str();
      const int replay = madgraph_detail::run_helper(
          {config.python_executable, config.helper_path, "--config", configuration,
           "--output", output, "--precision-replay"}, log, watchdog_budget);
      result.precision_build_json = madgraph_detail::read_text(output + "/precision-result.json");
      if (replay == 0) {
        const auto basename = library.substr(library.find_last_of('/') + 1);
        madgraph_detail::Reference wide(output + "/precision/" + basename);
        compare_reference(wide, false, false);
        result.message += " Rechecked discrepancies using the same points, helicities and MadGraph sources with 113-bit arithmetic.";
        if (result.status == "FAIL" && masses.size() >= 4 &&
            (massless || replay_nonzero) &&
            std::all_of(result.rows.begin(), result.rows.end(), [&](const MadGraphHelicityReport& row) {
              return row.report.passed || ((replay_nonzero || row.expected_exact_zero) && row.report.evaluation_errors == 0);
            })) {
          std::ostringstream unprojected;
          write_madgraph_validation_report_json(unprojected, result);
          result.unprojected_precision_report = unprojected.str();
          madgraph_detail::Reference chart(output + "/precision/chart_" + basename);
          auto prepare_spinors = [&]() {
            if (chart.has_spinors()) return true;
            const unsigned budget = options.preparation_timeout_seconds
                ? options.preparation_timeout_seconds
                : std::max(preparation_budget, config.spinas_replay_timeout_seconds);
            const auto replay_config = workspace.path() + "/spinas-configuration.json";
            madgraph_detail::write_configuration(replay_config, process, config, budget);
            const int built = madgraph_detail::run_helper(
                {config.python_executable, config.helper_path, "--config", replay_config, "--output",
                 output, "--spinas-include", config.spinas_include_directory}, log,
                madgraph_detail::watchdog_limit(budget));
            if (built != 0) {
              result.build_log += "\n[SPINAS precision replay]\n" + madgraph_detail::read_tail(log);
              return false;
            }
            chart.load_spinors(output + "/precision/spinas/spinors.so");
            for (const auto& p : process.get_parameters()) spinor_parameters.push_back(std::real(p));
            if (!massless) chart.synchronize_masses(config.leg_order, spinor_parameters);
            return true;
          };
          // Both chart comparisons must use exactly the same derived masses.
          if (!massless && !prepare_spinors()) {
            result.message += " Binary128 external masses unavailable.";
            return result;
          }
          compare_reference(chart, true, false);
          result.message += massless
              ? " Reconstructed the massless COM kinematics at 113 bits using the sampled beam energy."
              : " Reconstructed the COM kinematics at 113 bits using the sampled beam momentum and external masses.";
          result.message += " The reference replay preserves outgoing momentum ratios. The HEPCAT values use "
              "the original momenta. Both earlier comparisons and the maximum component change relative "
              "to the larger beam energy are recorded.";
          if (selective && replay_nonzero && result.status == "FAIL" &&
              !config.spinas_include_directory.empty() &&
              std::all_of(result.rows.begin(), result.rows.end(), [](const MadGraphHelicityReport& row) {
                return row.report.passed || (!row.expected_exact_zero && !row.report.evaluation_errors);
              })) {
            const bool built = prepare_spinors();
            result.spinor_build_json = madgraph_detail::read_text(output + "/spinas-result.json");
            if (built) {
              std::size_t expected = 0;
              for (std::size_t i=0; i<result.rows.size(); ++i) {
                if (result.rows[i].report.mismatches != chart_outliers[i].size())
                  throw std::runtime_error("Incomplete chart mismatch inventory.");
                expected += chart_outliers[i].size();
              }
              std::ostringstream old;
              write_madgraph_validation_report_json(old, result);
              result.reference_chart_report = old.str();
              // Freeze the independent input inventory before the matched pass.
              result.chart_mismatch_points = chart_outliers;
              result.chart_mismatch_points.resize(result.rows.size());
              for (auto& indices : result.chart_mismatch_points)
                for (auto& index : indices) index += options.point_offset + 1;
              compare_reference(chart, true, true);
              if (result.matched_points.size() != expected || !expected)
                throw std::runtime_error("Incomplete matched binary128 replay.");
              result.message += " Rechecked the remaining nonzero discrepancies with SPINAS and MadGraph "
                  "on the same 113-bit on-shell momenta. All previous comparisons are retained.";
            } else {
              result.message += " Matched SPINAS precision replay unavailable.";
            }
          }
        }
      } else {
        const auto replay_log = madgraph_detail::read_tail(log);
        result.build_log += "\n[precision replay]\n" + replay_log;
        result.message += " MadGraph binary128 replay was unavailable. " +
            madgraph_detail::preparation_failure_message(replay_log, replay);
      }
    }
  } catch (const std::exception& error) {
    result.passed = false;
    result.status = "ERROR";
    result.message = error.what();
  }
#else
  (void)process; (void)options; (void)progress;
  result.status = "UNAVAILABLE";
  result.message = "This MadGraph validation bridge currently requires macOS or Linux.";
#endif
  return result;
}

inline void print_madgraph_validation_report(std::ostream& out, const MadGraphValidationReport& report) {
  out << "MadGraph helicity validation: " << report.status << '\n'
      << "Seed: " << report.seed << '\n' << report.message << '\n';
  for (const auto& row : report.rows) {
    out << (row.helicities.empty() ? "  Polarization sum" : "  Helicity");
    for (int h : row.helicities) out << ' ' << h;
    out << ": " << row.report.status << "; " << row.report.compared_points
        << '/' << row.report.requested_points << " points; max relative error "
        << row.report.maximum_relative_error << "; max absolute error "
        << row.report.maximum_absolute_error << "; mismatches " << row.report.mismatches
        << "; evaluation errors " << row.report.evaluation_errors;
    if (row.expected_exact_zero)
      out << "; symbolic zero, absolute tolerance " << row.zero_absolute_tolerance;
    out << '\n';
    if (row.report.has_first_failure) {
      const auto& failure = row.report.first_failure;
      out << "    First failing point " << failure.point_index << ": " << failure.message << '\n';
      for (std::size_t leg = 0; leg < failure.momenta.size(); ++leg) {
        out << "    p" << leg + 1 << " =";
        for (auto component : failure.momenta[leg]) out << ' ' << component;
        out << '\n';
      }
    }
  }
}

inline void write_madgraph_validation_report_json(
    std::ostream& out, const MadGraphValidationReport& report) {
  using madgraph_detail::json_number;
  using madgraph_detail::json_string;
  out << "{\"Status\":" << json_string(report.status) << ",\"Passed\":"
      << (report.passed ? "true" : "false") << ",\"Seed\":" << report.seed
      << ",\"Message\":" << json_string(report.message) << ",\"Rows\":[";
  for (std::size_t index = 0; index < report.rows.size(); ++index) {
    if (index) out << ',';
    const auto& row = report.rows[index];
    const auto& value = row.report;
    out << "{\"Kind\":" << json_string(row.helicities.empty() ? "PolarizationSum" : "FixedHelicity")
        << ",\"Helicities\":[";
    for (std::size_t leg = 0; leg < row.helicities.size(); ++leg) {
      if (leg) out << ',';
      out << row.helicities[leg];
    }
    out << "],\"ExpectedExactZero\":" << (row.expected_exact_zero ? "true" : "false");
    if (row.expected_exact_zero) {
      out << ",\"ZeroAbsoluteTolerance\":";
      json_number(out, row.zero_absolute_tolerance);
    }
    out << ",\"Status\":" << json_string(value.status) << ",\"Passed\":"
        << (value.passed ? "true" : "false") << ",\"Points\":" << value.compared_points
        << ",\"RequestedPoints\":" << value.requested_points
        << ",\"GeneratedPoints\":" << value.generated_points
        << ",\"ComparedPoints\":" << value.compared_points
        << ",\"Mismatches\":" << value.mismatches
        << ",\"EvaluationErrors\":" << value.evaluation_errors
        << ",\"MaximumRelativeError\":";
    json_number(out, value.maximum_relative_error);
    out << ",\"MaximumAbsoluteError\":"; json_number(out, value.maximum_absolute_error);
    out << ",\"MinimumCenterOfMassEnergy\":"; json_number(out, value.minimum_center_of_mass_energy);
    out << ",\"MaximumCenterOfMassEnergy\":"; json_number(out, value.maximum_center_of_mass_energy);
    out << ",\"Message\":" << json_string(value.message) << ",\"FirstFailure\":";
    if (!value.has_first_failure) out << "null";
    else {
      const auto& failure = value.first_failure;
      out << "{\"Point\":" << failure.point_index << ",\"Momenta\":[";
      for (std::size_t leg = 0; leg < failure.momenta.size(); ++leg) {
        if (leg) out << ',';
        out << '[';
        for (std::size_t component = 0; component < 4; ++component) {
          if (component) out << ',';
          json_number(out, failure.momenta[leg][component]);
        }
        out << ']';
      }
      out << "],\"HEPCATValue\":"; json_number(out, failure.hepcat_value);
      out << ",\"MadGraphValue\":"; json_number(out, failure.reference_value);
      out << ",\"AbsoluteError\":"; json_number(out, failure.absolute_error);
      out << ",\"RelativeError\":"; json_number(out, failure.relative_error);
      out << ",\"Message\":" << json_string(failure.message) << '}';
    }
    out << '}';
  }
  out << "],\"BuildLog\":" << json_string(report.build_log)
      << ",\"ReferenceBuildJSON\":" << json_string(report.reference_build_json);
  if (!report.native_precision_report.empty()) {
    out << ",\"NativePrecisionComparison\":" << report.native_precision_report
        << ",\"PrecisionBuildJSON\":" << json_string(report.precision_build_json);
  }
  if (!report.unprojected_precision_report.empty()) {
    out << ",\"UnprojectedBinary128Comparison\":" << report.unprojected_precision_report
        << ",\"MaximumChartComponentChangeOverBeamEnergy\":";
    json_number(out, report.maximum_chart_change);
  }
  if (!report.spinor_build_json.empty())
    out << ",\"SPINASPrecisionBuildJSON\":" << json_string(report.spinor_build_json);
  if (!report.reference_chart_report.empty()) {
    out << ",\"ReferenceChartComparison\":" << report.reference_chart_report
        << ",\"ChartMismatchPoints\":[";
    for (std::size_t row=0; row<report.chart_mismatch_points.size(); ++row) {
      if (row) out << ',';
      out << '[';
      const auto& points = report.chart_mismatch_points[row];
      for (std::size_t i=0; i<points.size(); ++i) {
        if (i) out << ',';
        out << points[i];
      }
      out << ']';
    }
    out << "],\"MatchedBinary128\":[";
    bool first = true;
    for (const auto& item : report.matched_points) {
      if (!first) out << ',';
      first = false;
      out << "{\"RowIndex\":" << item.row << ",\"Point\":" << item.point << ",\"OriginalHEPCATValue\":";
      json_number(out, item.original);
      out << ",\"HEPCATValue\":"; json_number(out, item.replay);
      out << ",\"MadGraphValue\":"; json_number(out, item.reference);
      out << '}';
    }
    out << ']';
  }
  out << "}\n";
}

inline void print_madgraph_validation_report(const MadGraphValidationReport& report, std::ostream& out) {
  print_madgraph_validation_report(out, report);
}

inline void write_madgraph_validation_report_json(
    const MadGraphValidationReport& report, std::ostream& out) {
  write_madgraph_validation_report_json(out, report);
}

inline void write_madgraph_validation_report_json(
    const std::string& path, const MadGraphValidationReport& report) {
  std::ofstream out(path.c_str());
  if (!out) throw std::runtime_error("Could not open the MadGraph validation report file.");
  write_madgraph_validation_report_json(out, report);
  if (!out) throw std::runtime_error("Writing the MadGraph validation report failed.");
}

} // namespace hepcat_spinas
#endif
