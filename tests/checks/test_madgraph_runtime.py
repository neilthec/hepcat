"""Test the production MadGraph C++ runtime without installing MadGraph.

A tiny reference library and helper exercise the actual subprocess, dynamic
loading, spin sums, comparison and reporting code. They do not reproduce the
comparison algorithm. All generated fixtures live in one temporary directory.
"""

# HEPCAT - High Energy Physics Constructive Amplitude Tool
#
# Copyright (C) 2026 Neil Christensen
#
# This file is part of HEPCAT.
#
# HEPCAT is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# HEPCAT is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with HEPCAT.  If not, see <https://www.gnu.org/licenses/>.


import ctypes
import importlib.util
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest


REFERENCE_SOURCE = r'''
#include <cmath>
extern "C" int hepcat_mg_initialize() { return INIT_STATUS; }
extern "C" void hepcat_mg_evaluate(const double* p, const int* h, double* answer) {
  // MG receives ordinary helicities: a doubled massive-vector label would
  // be invalid here. This also tests the runtime's spin-label conversion.
  for (int leg = 0; leg < 4; ++leg) {
    if (h[leg] < -1 || h[leg] > 1) { *answer = NAN; return; }
  }
  *answer = REFERENCE_VALUE;
}
@SUM_INTERFACE@
'''

MATCHED_SPINS = r'''
#include <cstddef>
extern "C" void hepcat_mg_chart_point(const double*, void*) {}
extern "C" double hepcat_mg_chart_delta() { return 1e-16; }
extern "C" int hepcat_mg_set_masses(const void*) { return 0; }
extern "C" int hepcat_spinas_masses(int (*store)(const void*), const std::size_t*,
    const long double*, std::size_t, std::size_t) { return store(nullptr); }
extern "C" int hepcat_spinas_chart(void (*)(const double*, void*), const double* p,
    const int* h, const std::size_t*, const long double*, std::size_t,
    std::size_t, long double* answer) {
  // Only the failing photon assignment at the flagged points is eligible.
  // Native outgoing photon labels have the opposite sign from HELAS.
  // A zero label on either fermion would skip the massive spin sum.
  if (!h || std::abs(h[0]) != 1 || std::abs(h[1]) != 1 ||
      h[2] != -2 || h[3] != 2 || p[11] <= 0) return 1;
  *answer = 1.25L;
  return 0;
}
'''

# This adapter accepts a whole massive spin sum. Make the polarized entry
# fail so an accidental loop or a missing fixed-row dispatch cannot pass.
MATCHED_FIXED = MATCHED_SPINS.replace("*answer = 1.25L;", "return 1;") + r'''
extern "C" int hepcat_spinas_chart_fixed(void (*)(const double*, void*), const double* p,
    const int* h, const std::size_t*, const long double*, std::size_t,
    std::size_t, long double* answer) {
  if (!h || h[0] || h[1] || h[2] != -2 || h[3] != 2 || p[11] <= 0) return 1;
  *answer = 5;
  return 0;
}
'''

HELPER_SOURCE = r'''
import argparse
import json
import os
from pathlib import Path
import shutil
import sys

parser = argparse.ArgumentParser()
parser.add_argument("--config", type=Path, required=True)
parser.add_argument("--output", type=Path, required=True)
parser.add_argument("--precision-replay", action="store_true")
parser.add_argument("--spinas-include")
args = parser.parse_args()
config = json.loads(args.config.read_text())
output = args.output
output.mkdir(exist_ok=args.precision_replay or bool(args.spinas_include))
mode = os.environ.get("HEPCAT_MG_RUNTIME_TEST_MODE", "pass")
fast_chart = mode == "mixed_matched_fixed"
if fast_chart:
    mode = "mixed_matched"

try:
    assert config["PhysicalPDGs"] == [11, -11, 22, 22]
    assert config["AllowedParticlePDGs"] == [11, 22]
    assert config["Masses"] == [1, 1, 0, 0]
    assert config["ParameterMap"] == {"coupling": "g"}
    assert config["ParameterRules"] == {"other": 7}
    assert config["TimeConstraint"] > 0
    if fast_chart:
        with (Path(__file__).parent / "limits.txt").open("a") as limits:
            print(config["TimeConstraint"], file=limits)
    assert config["ZeroWidths"] is True
    if mode == "width_parameter":
        assert len(config["Parameters"]) == 2
        assert config["Parameters"][1] == {"Name": "width", "Value": 0}
    elif mode == "literal_width":
        assert len(config["Parameters"]) == 1
    assert config["OptimizationLevel"] == (3 if mode == "optimized" else 0)
    coupling = config["Parameters"][0]["Value"]
    assert config["Parameters"][0]["Name"] == "coupling"
    assert coupling in (1, 3)
    if mode == "helper_error":
        raise RuntimeError("Deliberate model mismatch: g does not match.")
    if mode == "cooperative_timeout":
        raise RuntimeError("The MadGraph preparation time limit expired.")
    library = ("wrong" if mode == "wrong" else
               "polarized" if mode in ("helicity_sensitive", "fast_rows", "fast_subset") else
               "bad_init" if mode == "bad_init" else
               "updated" if coupling == 3 else "good")
    suffix = ".dylib" if sys.platform == "darwin" else ".so"
    if mode == "mixed_matched" and args.spinas_include:
        (output / "precision/spinas").mkdir()
        adapter = "sparse_fixed" if fast_chart else "sparse_unresolved"
        shutil.copyfile(Path(__file__).parent / (adapter + suffix),
                        output / "precision/spinas/spinors.so")
        (output / "spinas-result.json").write_text(json.dumps({"Status": "READY"}))
        sys.exit(0)
    if mode in ("mixed_replay", "mixed_replay_failure", "mixed_matched"):
        library = "sparse_native"
        if args.precision_replay:
            library = "sparse_wide" if mode == "mixed_replay" else "sparse_unresolved"
            (output / "precision").mkdir()
            shutil.copyfile(Path(__file__).parent / (library + suffix),
                            output / "precision" / ("libhepcat_madgraph" + suffix))
            if mode == "mixed_matched":
                shutil.copyfile(Path(__file__).parent / (library + suffix),
                                output / "precision" / ("chart_libhepcat_madgraph" + suffix))
            (output / "precision-result.json").write_text(json.dumps({"Status": "READY"}))
            sys.exit(0)
    shutil.copyfile(Path(__file__).parent / (library + suffix),
                    output / ("libhepcat_madgraph" + suffix))
    result = {"Status": "READY", "MatchedCoupling": coupling,
              "ZeroWidths": config["ZeroWidths"]}
except Exception as error:
    result = {"Status": "ERROR", "Message": str(error)}
    (output / "build.log").write_text("Useful compiler/model diagnostic.\n")
    (output / "result.json").write_text(json.dumps(result))
    print("MadGraph reference preparation failed: " + str(error), file=sys.stderr)
    sys.exit(1)
(output / "result.json").write_text(json.dumps(result))
'''


DRIVER_SOURCE = r'''
#include @RUNTIME_HEADER@
#include <iostream>

struct Process {
  static const std::size_t leg_count = 4;
  using Spins = std::array<int, 4>;
  using Parameters = std::array<cdouble, 1>;
  Parameters parameters = {{cdouble(1, 0)}};
  int phase_mode = 0;
  ldouble probability_sum = 2;
  ldouble amp2() const { return probability_sum; }
  std::array<ldouble, 4> external_masses = {{1, 1, 0, 0}};

  const Parameters& get_parameters() const { return parameters; }
  const std::array<ldouble, 4>& masses() const { return external_masses; }
  static std::array<std::size_t, 2> incoming_legs() { return {{0, 1}}; }
  static std::atomic<unsigned>& setups() { static std::atomic<unsigned> n(0); return n; }
  void set_momenta(const hepcat_spinas::Momenta<4>&) { ++setups(); }
  cdouble amp(const Spins& spins) {
    if (phase_mode == 4 && spins[2] < 0) throw std::runtime_error("Invalid polarized result");
    if (phase_mode == 3) return spins[2] < 0 ? cdouble(3, 0) : cdouble(1, 0);
    if (phase_mode == 1) return cdouble(0, 1) * parameters[0];
    if (phase_mode == 2) {
      const cdouble phases[4] = {cdouble(1, 0), cdouble(0, 1),
                                cdouble(-1, 0), cdouble(0, -1)};
      const int index = (spins[2] > 0 ? 2 : 0) + (spins[3] > 0 ? 1 : 0);
      return phases[index] * parameters[0];
    }
    return parameters[0];
  }
};

struct FastRows : Process {
  cdouble amp(const Spins&) {
    throw std::logic_error("Fixed helicity unexpectedly enumerated massive spins");
  }
  ldouble fixed_helicity_spin_sum(const Spins& spins) const {
    if (spins[0] || spins[1] || std::abs(spins[2]) != 2 || std::abs(spins[3]) != 2)
      throw std::logic_error("Expected original doubled helicities and summed massive slots");
    // The first outgoing MG photon is leg 4 with reversed helicity.
    // Sum four massive spin states here. The runtime applies the 1/8 factor.
    return 4 * (spins[3] < 0 ? 9 : 1);
  }
};

// These fixtures have the generated width-control interface. Their normal
// amplitudes deliberately disagree with the zero-width reference, so a PASS
// requires the validator to disable literal widths and declared width roles.
struct LiteralWidthProcess : Process {
  bool widths_enabled = true;
  bool momenta_ready = true;
  unsigned parameter_updates = 0, width_updates = 0, momentum_updates = 0;
  ldouble momentum_marker = 17;
  void set_parameters(const Parameters& values) {
    parameters = values; ++parameter_updates; momenta_ready = false;
  }
  void set_widths_enabled(bool enabled) {
    widths_enabled = enabled; ++width_updates; momenta_ready = false;
  }
  void set_momenta(const hepcat_spinas::Momenta<4>& point) {
    ++momentum_updates; momentum_marker = point[0][0]; momenta_ready = true;
  }
  cdouble amp(const Spins&) {
    if (!momenta_ready) throw std::logic_error("Missing momenta in width fixture");
    return (widths_enabled ? cdouble(2,1) : cdouble(1,0))*parameters[0];
  }
};

struct ParameterWidthProcess : LiteralWidthProcess {
  using Parameters = std::array<cdouble, 2>;
  Parameters width_parameters = {{cdouble(1,0),cdouble(3.5L,0)}};
  const Parameters& get_parameters() const { return width_parameters; }
  void set_parameters(const Parameters& values) {
    width_parameters = values; ++parameter_updates; momenta_ready = false;
  }
  cdouble amp(const Spins&) {
    if (!momenta_ready) throw std::logic_error("Missing momenta in width fixture");
    const bool nonzero_width = widths_enabled || width_parameters[1] != cdouble(0,0);
    return (nonzero_width ? cdouble(2,1) : cdouble(1,0))*width_parameters[0];
  }
};

template<class WidthProcess>
void run_width_case(WidthProcess& process,
                    const hepcat_spinas::MadGraphConfiguration& config,
                    const hepcat_spinas::MadGraphValidationOptions& options) {
  const auto original_parameters = process.get_parameters();
  const cdouble original_amplitude = process.amp(typename WidthProcess::Spins{{-1,-1,-2,-2}});
  const auto report = hepcat_spinas::validate_madgraph(process,config,options);
  const bool preserved = process.get_parameters() == original_parameters &&
    process.widths_enabled && process.momenta_ready && process.parameter_updates == 0 &&
    process.width_updates == 0 && process.momentum_updates == 0 && process.momentum_marker == 17 &&
    process.amp(typename WidthProcess::Spins{{-1,-1,-2,-2}}) == original_amplitude;
  std::cout << "{\"Validation\":";
  hepcat_spinas::write_madgraph_validation_report_json(report,std::cout);
  std::cout << ",\"CallerPreserved\":" << (preserved ? "true" : "false")
            << ",\"OriginalAmplitudeSquared\":" << std::norm(original_amplitude) << '}';
}

int main(int argc, char** argv) {
  using namespace hepcat_spinas;
  const std::string mode = argc > 1 ? argv[1] : "pass";
  const std::string directory = @FIXTURE_DIRECTORY@;
  setenv("HEPCAT_MG_RUNTIME_TEST_MODE", mode.c_str(), 1);

  MadGraphValidationOptions options;
  options.seed = 0;
  options.points = 7;
  options.progress_every = 0;
  if (argc > 2) options.workers = std::stoull(argv[2]);
  if (argc > 3) options.point_offset = std::stoull(argv[3]);
  if (argc > 4) options.preparation_timeout_seconds = std::stoul(argv[4]);
  MadGraphConfiguration config;
  config.madgraph_directory = "/fixture/no-MadGraph-required";
  config.model = "fixture";
  if (mode == "mixed_matched_fixed")
    config.spinas_replay_timeout_seconds = madgraph_detail::spinas_replay_allowance(
        directory + "/process.cpp");
  config.python_executable = @PYTHON_EXECUTABLE@;
  config.helper_path = directory + "/helper.py";
  config.leg_order = {0, 1, 2, 3};
  config.physical_pdgs = {11, -11, 22, 22};
  config.allowed_particle_pdgs = {11, 22};
  config.spin2 = {1, 1, 2, 2};
  config.helicities = {{0, 0, -2, -2}, {0, 0, -2, 2},
                       {0, 0, 2, -2}, {0, 0, 2, 2}};
  config.parameter_names = {"coupling"};
  config.parameter_map = {{"coupling", "g"}};
  config.parameter_rules = {{"other", 7}};
  config.normalization = ldouble(0.125L);
  if (mode == "optimized") config.optimization_level = 3;
  if (mode == "bad_optimization") config.optimization_level = 4;
  if (mode == "sum_api" || mode == "legacy_sum_api") {
    const std::string library = directory + (mode == "sum_api" ? "/good" : "/legacy") + @LIBRARY_SUFFIX@;
    madgraph_detail::Reference reference(library);
    if (mode == "legacy_sum_api") {
      try {
        reference.evaluate_sum(std::vector<double>(16));
      } catch (const std::runtime_error&) {
        std::cout << "{\"HasSum\":" << (reference.has_sum() ? "true" : "false")
                  << ",\"Rejected\":true}";
        return 0;
      }
      return 4;
    }
    std::cout << "{\"HasSum\":" << (reference.has_sum() ? "true" : "false")
              << ",\"RawSum\":" << reference.evaluate_sum(std::vector<double>(16)) << "}";
    return 0;
  }

  if (mode == "literal_width") {
    LiteralWidthProcess process;
    run_width_case(process,config,options);
    return 0;
  }
  if (mode == "width_parameter" || mode == "bad_width_index") {
    ParameterWidthProcess process;
    config.parameter_names.push_back("width");
    config.width_parameter_indices = {mode == "bad_width_index" ? std::size_t(2) : std::size_t(1)};
    run_width_case(process,config,options);
    return 0;
  }
  if (mode == "legacy_width_roles") config.width_parameter_indices = {0};

  if (mode == "fast_rows" || mode == "fast_subset") {
    FastRows process;
    config.leg_order = {0, 1, 3, 2};
    config.check_polarization_sum = true;
    config.complete_polarization_sum = mode == "fast_rows";
    if (!config.complete_polarization_sum)
      config.helicities = {{0, 0, 2, -2}, {0, 0, -2, 2}};
    process.probability_sum = config.complete_polarization_sum ? 10 : 5;
    write_madgraph_validation_report_json(validate_madgraph(process, config, options), std::cout);
    return 0;
  }

  Process process;
  if (mode == "all_summed" || mode == "bad_summed" || mode == "bad_row" || mode == "selected_summed") {
    if (mode == "bad_row") process.phase_mode = 4;
    config.check_polarization_sum = true;
    config.complete_polarization_sum = mode != "selected_summed";
    if (mode == "bad_summed") process.probability_sum *= 1.5L;
    if (mode == "selected_summed") {
      config.helicities.resize(1);
      process.probability_sum = 0.5L;
    }
  }
  if (mode == "mixed_replay" || mode == "mixed_replay_failure" ||
      mode == "mixed_matched" || mode == "mixed_matched_fixed") {
    if (mode == "mixed_matched" || mode == "mixed_matched_fixed") config.spinas_include_directory = directory;
    config.check_polarization_sum = true;
    config.complete_polarization_sum = true;
    config.replay_binary128 = true;
  }
  if (mode == "global_phase") process.phase_mode = 1;
  if (mode == "helicity_phases") process.phase_mode = 2;
  if (mode == "helicity_sensitive") process.phase_mode = 3;
  MadGraphValidationReport report;
  if (mode == "watchdog") {
    const std::string pid_file = directory + "/watchdog.pid";
    const std::string script = "import os,time;open(" +
      madgraph_detail::json_string(pid_file) + ",'w').write(str(os.getpid()));time.sleep(30)";
    const int status = madgraph_detail::run_helper(
      {config.python_executable, "-c", script}, directory + "/watchdog.log", 1);
    report.status = status == 124 ? "TIMEOUT" : "ERROR";
    report.message = std::to_string(status);
    report.seed = 0;
  } else {
    if (mode == "unavailable") {
      config.available = false;
      config.reason = "MadGraph is intentionally absent from this test.";
    } else if (mode == "zero_points") options.points = 0;
    else if (mode == "bad_tolerance") options.relative_tolerance = -1;
    else if (mode == "bad_order") config.leg_order = {1, 0, 2, 3};
    else if (mode == "bad_helicity") config.helicities[0][2] = 0;
    else if (mode == "bad_particle_filter") config.allowed_particle_pdgs = {22};
    else if (mode == "vectors") config.spin2[0] = config.spin2[1] = 2;
    if (mode == "update_parameters") {
      report = validate_madgraph(process, config, options);
      if (!report.passed) {
        write_madgraph_validation_report_json(report, std::cout);
        return 0;
      }
      process.parameters[0] = cdouble(3, 0);
    }
    report = validate_madgraph(process, config, options, &std::cerr);
  }
  if (mode == "all_summed" && options.workers && Process::setups() != options.points) return 7;
  write_madgraph_validation_report_json(report, std::cout);
}
'''


class MadGraphRuntimeTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        if os.name != "posix":
            raise unittest.SkipTest("The MadGraph runtime currently supports macOS and Linux.")
        compiler = shutil.which("clang++") or shutil.which("g++")
        if not compiler:
            raise unittest.SkipTest("A C++ compiler is needed for the runtime fixtures.")
        cls.repository = Path(__file__).resolve().parents[2]
        spinas = Path(os.environ.get("HEPCAT_SPINAS_DIRECTORY", cls.repository.parent / "spinas"))
        include = spinas / "include"
        if not (include / "spinas.h").is_file():
            raise unittest.SkipTest("SPINAS headers were not found; set HEPCAT_SPINAS_DIRECTORY.")
        cls.temporary = tempfile.TemporaryDirectory(prefix="hepcat-mg-runtime-test-")
        cls.addClassCleanup(cls.temporary.cleanup)
        cls.directory = Path(cls.temporary.name)
        cls.suffix = ".dylib" if sys.platform == "darwin" else ".so"
        shared_flags = ["-dynamiclib"] if sys.platform == "darwin" else ["-shared", "-fPIC"]
        bad_point = "h[2] > 0 && h[3] < 0 && p[11] > 0"
        for name, value, init in (("sparse_native", f"({bad_point} ? 2 : 1)", 0),
                                  ("sparse_wide", f"({bad_point} ? 1 : NAN)", 0),
                                  ("sparse_unresolved", f"({bad_point} ? 1.25 : NAN)", 0),
                                  ("sparse_fixed", 1, 0), ("good", 1, 0), ("wrong", 2, 0),
                                  ("polarized", "(h[2] > 0 ? 9 : 1)", 0),
                                  ("updated", 9, 0), ("bad_init", 1, 1), ("legacy", 1, 0)):
            source = cls.directory / (name + ".cpp")
            source.write_text(REFERENCE_SOURCE.replace("REFERENCE_VALUE", str(value))
                              .replace("INIT_STATUS", str(init))
                              .replace("@SUM_INTERFACE@", "" if name == "legacy" else
                                       'extern "C" void hepcat_mg_evaluate_sum(const double*, double* answer) '
                                       '{ *answer = ' + ("16" if name == "sparse_native" else "NAN" if name.startswith("sparse_") else
                                         "80" if name == "polarized" else
                                         '16 * ' + str(value)) + '; }')
                              + (MATCHED_SPINS if name == "sparse_unresolved" else
                                 MATCHED_FIXED if name == "sparse_fixed" else ""))
            cls.compile([compiler, "-std=c++11"] + shared_flags +
                        [str(source), "-o", str(cls.directory / (name + cls.suffix))])
        (cls.directory / "helper.py").write_text(HELPER_SOURCE)
        source = (DRIVER_SOURCE
                  .replace("@RUNTIME_HEADER@", json.dumps(str(cls.repository / "source/internal/export/madgraph-runtime.hpp")))
                  .replace("@FIXTURE_DIRECTORY@", json.dumps(str(cls.directory)))
                  .replace("@PYTHON_EXECUTABLE@", json.dumps(sys.executable))
                  .replace("@LIBRARY_SUFFIX@", json.dumps(cls.suffix)))
        driver = cls.directory / "driver.cpp"
        driver.write_text(source)
        cls.executable = cls.directory / "runtime-test"
        arguments = [compiler, "-std=c++11", "-Wall", "-Wextra", "-Werror",
                     "-DWITH_LONG_DOUBLE", "-isystem", str(include), str(driver),
                     "-o", str(cls.executable)]
        if sys.platform != "darwin":
            arguments.extend(["-ldl", "-pthread"])
        cls.compile(arguments)

    @classmethod
    def compile(cls, command):
        result = subprocess.run(command, cwd=cls.directory, text=True,
                                stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                timeout=120)
        if result.returncode:
            raise AssertionError("Could not compile runtime fixture:\n" + result.stdout)

    def run_case(self, mode, workers=1, offset=0, timeout=0):
        result = subprocess.run([str(self.executable), mode, str(workers), str(offset), str(timeout)],
                                cwd=self.directory,
                                text=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                                timeout=20)
        self.assertEqual(result.returncode, 0, result.stderr)
        report = json.loads(result.stdout)
        if mode in ("mixed_matched", "mixed_matched_fixed") and workers > 1:
            # Check that the four passes actually split the work. Sparse
            # replays need at most one worker per original outlier.
            ranges = [int(line.split(" using ")[1].split()[0])
                      for line in result.stderr.splitlines() if "phase-space range(s)" in line]
            n = min(workers, len(report["MatchedBinary128"]))
            self.assertEqual(ranges, [workers, n, n, n])
        return report

    def test_raw_native_sum_has_no_averages_or_symmetry_factor(self):
        report = self.run_case("sum_api")
        self.assertTrue(report["HasSum"])
        self.assertEqual(report["RawSum"], 16)

    def test_older_fixed_helicity_reference_stays_loadable(self):
        report = self.run_case("legacy_sum_api")
        self.assertFalse(report["HasSum"])
        self.assertTrue(report["Rejected"])

    def test_optimized_configuration_reaches_builder(self):
        self.assertEqual(self.run_case("optimized")["Status"], "PASS")
        report = self.run_case("bad_optimization")
        self.assertEqual(report["Status"], "ERROR")
        self.assertIn("optimization", report["Message"])

    def test_all_massless_helicity_rows_pass(self):
        report = self.run_case("pass")
        self.assertTrue(report["Passed"])
        self.assertEqual(report["Status"], "PASS")
        self.assertEqual(len(report["Rows"]), 4)
        self.assertEqual({tuple(row["Helicities"]) for row in report["Rows"]},
                         {(0, 0, -2, -2), (0, 0, -2, 2),
                          (0, 0, 2, -2), (0, 0, 2, 2)})
        for row in report["Rows"]:
            self.assertEqual(row["ComparedPoints"], 7)
            self.assertEqual(row["MaximumRelativeError"], 0)

    def test_fast_rows_use_original_helicities_and_one_normalization(self):
        for mode, count in (("fast_rows", 4), ("fast_subset", 2)):
            with self.subTest(mode=mode):
                report = self.run_case(mode)
                self.assertTrue(report["Passed"], report)
                self.assertEqual([row["Kind"] for row in report["Rows"]],
                                 ["FixedHelicity"] * count + ["PolarizationSum"])
                for row in report["Rows"]:
                    self.assertEqual(row["ComparedPoints"], 7)
                    self.assertEqual(row["MaximumAbsoluteError"], 0)

    def test_parallel_ranges_match_the_serial_reports(self):
        # Uneven slices and nonzero offsets exercise both levels of indexing.
        # Include failed rows, a selected sum, and both precision replays.
        for mode in ("all_summed", "fast_rows", "fast_subset", "bad_summed",
                     "mixed_replay", "mixed_replay_failure", "mixed_matched", "mixed_matched_fixed"):
            with self.subTest(mode=mode):
                serial = self.run_case(mode, 1, 5)
                self.assertEqual(self.run_case(mode, 3, 5), serial)
                if mode.startswith("mixed_matched"):
                    self.assertEqual(self.run_case(mode, 7, 5), serial)
                if mode == "bad_summed":
                    self.assertEqual(serial["Rows"][-1]["FirstFailure"]["Point"], 6)
        self.assertEqual(self.run_case("all_summed", 0)["Status"], "ERROR")

    def test_a_bad_row_retains_the_independent_sum(self):
        result = self.run_case("bad_row", 3)
        self.assertFalse(result["Passed"])
        self.assertEqual(result["Status"], "ERROR")
        self.assertEqual(result["Rows"][0]["EvaluationErrors"], 7)
        self.assertTrue(result["Rows"][-1]["Passed"])
        self.assertEqual(result["Rows"][-1]["ComparedPoints"], 7)

    def test_each_massless_assignment_and_the_exhaustive_sum(self):
        report = self.run_case("all_summed")
        self.assertTrue(report["Passed"])
        self.assertEqual([row["Kind"] for row in report["Rows"]],
                         ["FixedHelicity"] * 4 + ["PolarizationSum"])
        self.assertEqual(report["Rows"][-1]["ComparedPoints"], 7)
        bad = self.run_case("bad_summed")
        self.assertFalse(bad["Passed"])
        self.assertTrue(all(row["Passed"] for row in bad["Rows"][:-1]))
        summed = bad["Rows"][-1]
        self.assertEqual(summed["Mismatches"], 7)
        self.assertEqual(summed["FirstFailure"]["HEPCATValue"], 3)
        self.assertEqual(summed["FirstFailure"]["MadGraphValue"], 2)

    def test_mixed_masses_replay_only_measured_native_outliers(self):
        for mode, expected in (("mixed_replay", True), ("mixed_replay_failure", False)):
            with self.subTest(mode=mode):
                report = self.run_case(mode)
                self.assertEqual(report['Passed'], expected)
                raw = report['NativePrecisionComparison']['Rows']
                self.assertEqual(len(raw), 5)
                failed, = [r for r in raw if r['Mismatches']]
                self.assertTrue(0 < failed['Mismatches'] < 7)
                self.assertEqual([r['ComparedPoints'] for r in report['Rows']], [7] * 5)
                self.assertTrue(all(r['EvaluationErrors'] == 0 for r in report['Rows']))
                for before, after in zip(raw, report['Rows']):
                    if before['Passed']:
                        self.assertEqual(after, before)
                    else:
                        self.assertEqual(after['Mismatches'], 0 if expected else failed['Mismatches'])

    def test_large_native_replay_budget_is_bounded_and_respects_overrides(self):
        source = self.directory / "process.cpp"
        limits = self.directory / "limits.txt"
        self.addCleanup(source.unlink, missing_ok=True)
        for size, override, expected in ((1, 0, [600, 600, 600]),
                                         (12, 0, [600, 600, 3600]),
                                         (50, 0, [600, 600, 10800]),
                                         (12, 600, [600, 600, 600]),
                                         (12, 90, [90, 90, 90])):
            with self.subTest(mib=size, timeout=override):
                with source.open("wb") as stream:
                    stream.truncate(size * 1024 * 1024)
                limits.write_text("")
                report = self.run_case("mixed_matched_fixed", timeout=override)
                self.assertTrue(report["Passed"], report["Message"])
                # Ordinary MG, binary128 MG, then binary128 SPINAS.
                self.assertEqual(list(map(int, limits.read_text().split())), expected)

    def test_matched_replay_sums_massive_spins_and_retains_passing_rows(self):
        report = self.run_case("mixed_matched")
        fast = self.run_case("mixed_matched_fixed")
        self.assertTrue(fast["Passed"], fast["Message"])
        self.assertEqual(report["MatchedBinary128"], fast["MatchedBinary128"])
        self.assertEqual(report["Rows"], fast["Rows"])
        self.assertTrue(report["Passed"], report["Message"])
        old = report["ReferenceChartComparison"]["Rows"]
        self.assertEqual(len(old), 5)
        self.assertTrue(old[-1]["Passed"])
        self.assertGreater(len(report["MatchedBinary128"]), 0)
        for item in report["MatchedBinary128"]:
            self.assertEqual(item["RowIndex"], 1)
            self.assertEqual(item["OriginalHEPCATValue"], 0.5)
            self.assertEqual(item["HEPCATValue"], 0.625)
            self.assertEqual(item["MadGraphValue"], 0.625)
        for before, after in zip(old, report["Rows"]):
            if before["Passed"]:
                self.assertEqual(before, after)
            else:
                self.assertEqual(before["Mismatches"], len(report["MatchedBinary128"]))

    def test_partial_family_compares_the_requested_helicity_sum(self):
        report = self.run_case("selected_summed")
        self.assertTrue(report["Passed"])
        self.assertEqual(len(report["Rows"]), 2)
        self.assertEqual(report["Rows"][-1]["ComparedPoints"], 7)

    def test_unphysical_amplitude_phases_do_not_change_validation(self):
        # Independent external-state conventions may change an amplitude phase.
        # They cannot change its squared modulus for any helicity assignment.
        for mode in ("global_phase", "helicity_phases"):
            with self.subTest(mode=mode):
                report = self.run_case(mode)
                self.assertTrue(report["Passed"])
                self.assertEqual(report["Status"], "PASS")
                self.assertTrue(all(row["MaximumRelativeError"] == 0
                                    for row in report["Rows"]))

    def test_outgoing_vector_wavefunction_convention_is_converted(self):
        # The fixture has unequal polarized rates, so a helicity swap cannot
        # be hidden by parity or by the exhaustive helicity sum.
        report = self.run_case("helicity_sensitive")
        self.assertTrue(report["Passed"])
        self.assertEqual(len(report["Rows"]), 4)
        self.assertTrue(all(row["MaximumRelativeError"] == 0
                            for row in report["Rows"]))

    def test_wrong_reference_fails_and_keeps_the_point(self):
        report = self.run_case("wrong")
        self.assertFalse(report["Passed"])
        self.assertEqual(report["Status"], "FAIL")
        for row in report["Rows"]:
            self.assertEqual(row["Mismatches"], 7)
            failure = row["FirstFailure"]
            self.assertEqual(failure["Point"], 1)
            self.assertEqual(len(failure["Momenta"]), 4)
            self.assertEqual(failure["HEPCATValue"], 0.5)
            self.assertEqual(failure["MadGraphValue"], 1)

    def test_seed_zero_is_retained_and_replays_across_helicities(self):
        first = self.run_case("wrong")
        second = self.run_case("wrong")
        self.assertEqual(first["Seed"], 0)
        momenta = first["Rows"][0]["FirstFailure"]["Momenta"]
        self.assertTrue(all(row["FirstFailure"]["Momenta"] == momenta for row in first["Rows"]))
        self.assertEqual(momenta, second["Rows"][0]["FirstFailure"]["Momenta"])

    def test_builder_errors_have_readable_diagnostics(self):
        report = self.run_case("helper_error")
        self.assertEqual(report["Status"], "ERROR")
        self.assertFalse(report["Passed"])
        self.assertEqual(report["Message"], "Deliberate model mismatch: g does not match.")
        self.assertIn("Useful compiler/model diagnostic", report["BuildLog"])
        self.assertEqual(json.loads(report["ReferenceBuildJSON"])["Status"], "ERROR")

    def test_unavailable_backend_never_passes(self):
        report = self.run_case("unavailable")
        self.assertEqual(report["Status"], "UNAVAILABLE")
        self.assertFalse(report["Passed"])
        self.assertEqual(report["Rows"], [])

    def test_timeout_report_is_not_a_pass(self):
        report = self.run_case("cooperative_timeout")
        self.assertEqual(report["Status"], "ERROR")
        self.assertFalse(report["Passed"])
        self.assertIn("time limit", report["Message"])

    def test_outer_watchdog_terminates_its_child(self):
        report = self.run_case("watchdog")
        self.assertEqual(report["Status"], "TIMEOUT")
        self.assertEqual(report["Message"], "124")
        pid = int((self.directory / "watchdog.pid").read_text())
        with self.assertRaises(ProcessLookupError):
            os.kill(pid, 0)

    def test_invalid_settings_are_rejected(self):
        for mode in ("zero_points", "bad_tolerance", "bad_order", "bad_helicity"):
            with self.subTest(mode=mode):
                report = self.run_case(mode)
                self.assertEqual(report["Status"], "ERROR")
                self.assertFalse(report["Passed"])
                self.assertEqual(report["Rows"], [])

    def test_reference_particle_filter_cannot_exclude_external_particles(self):
        report = self.run_case("bad_particle_filter")
        self.assertEqual(report["Status"], "ERROR")
        self.assertFalse(report["Passed"])
        self.assertIn("allowed reference theory", report["Message"])
        self.assertEqual(report["Rows"], [])

    def test_runtime_parameters_are_forwarded_again_on_each_call(self):
        report = self.run_case("update_parameters")
        self.assertEqual(report["Status"], "PASS")
        self.assertEqual(json.loads(report["ReferenceBuildJSON"])["MatchedCoupling"], 3)

    def test_widths_are_disabled_only_on_a_private_process_copy(self):
        for mode in ("literal_width", "width_parameter"):
            with self.subTest(mode=mode):
                result = self.run_case(mode)
                self.assertTrue(result["CallerPreserved"])
                self.assertEqual(result["OriginalAmplitudeSquared"], 5)
                report = result["Validation"]
                self.assertEqual(report["Status"], "PASS")
                self.assertTrue(report["Passed"])
                self.assertTrue(json.loads(report["ReferenceBuildJSON"])["ZeroWidths"])
                self.assertTrue(all(row["MaximumRelativeError"] == 0 for row in report["Rows"]))

    def test_invalid_width_roles_fail_without_mutating_the_caller(self):
        result = self.run_case("bad_width_index")
        self.assertTrue(result["CallerPreserved"])
        report = result["Validation"]
        self.assertEqual(report["Status"], "ERROR")
        self.assertIn("width parameter index", report["Message"])
        self.assertFalse(report["Passed"])
        self.assertEqual(report["Rows"], [])

    def test_legacy_process_with_declared_width_roles_requires_reexport(self):
        report = self.run_case("legacy_width_roles")
        self.assertEqual(report["Status"], "ERROR")
        self.assertFalse(report["Passed"])
        self.assertIn("Re-export", report["Message"])
        self.assertEqual(report["Rows"], [])

    def test_massive_vector_labels_are_converted(self):
        # The fake library refuses any ordinary helicity outside {-1,0,1}.
        # This passes only when doubled SPINAS vector labels are converted.
        self.assertEqual(self.run_case("vectors")["Status"], "PASS")

    def test_failed_reference_initialization_is_an_error(self):
        report = self.run_case("bad_init")
        self.assertEqual(report["Status"], "ERROR")
        self.assertFalse(report["Passed"])
        self.assertIn("initialize", report["Message"])



class SummedBridgeTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        path = Path(__file__).resolve().parents[2] / "source/internal/export/madgraph-runtime.py"
        spec = importlib.util.spec_from_file_location("hepcat_madgraph_sum_builder", path)
        cls.builder = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(cls.builder)

    def test_optimization_is_an_explicit_bounded_integer(self):
        for level in range(4):
            flags = self.builder.optimization_flags(level)
            self.assertEqual("-O" + str(level) in flags, level != 0)
        for level in (-1, 4, True, False, "3", 3.0, None):
            with self.subTest(level=level):
                with self.assertRaises(self.builder.ValidationSetupError):
                    self.builder.optimization_flags(level)

    def test_complete_generated_helicity_table_including_continuations(self):
        source = """      PARAMETER (NCOMB=2)
C     DATA (NHEL(I,9),I=1,4)/0,0,0,0/
      DATA (NHEL(I,1),I=1,4)/-1,1,
     $ -1,1/
      DATA (NHEL(I,2),I=1,4)/1,-1,1,-1/
"""
        expected = [[-1, 1, -1, 1], [1, -1, 1, -1]]
        self.assertEqual(self.builder.complete_helicity_table(source, 4), expected)
        repeated_unit = ("      SUBROUTINE SMATRIX(P,ANS)\n" + source +
                         "      END\n      SUBROUTINE GET_NHEL(H)\n" + source + "      END\n")
        self.assertEqual(self.builder.complete_helicity_table(repeated_unit, 4), expected)
        for changed in (source.replace("NCOMB=2", "NCOMB=3"),
                        source.replace("I=1,4", "I=1,3"),
                        source.replace("NHEL(I,2)", "NHEL(I,1)")):
            with self.subTest(source=changed):
                with self.assertRaises(self.builder.ValidationSetupError):
                    self.builder.complete_helicity_table(changed, 4)

    def test_compiled_sum_really_visits_every_state_without_normalization(self):
        compiler = shutil.which("gfortran") or shutil.which("/opt/homebrew/bin/gfortran")
        if not compiler:
            self.skipTest("GNU Fortran is required for the native spin-sum fixture.")
        table = [[-1, -1], [-1, 1], [1, -1], [1, 1]]
        source = self.builder.summed_bridge("fixture_matrix", table, 2) + """
double precision function fixture_matrix(p, h, color)
  use iso_c_binding
  implicit none
  real(c_double) :: p(4,2)
  integer(c_int) :: h(2), color(2)
  fixture_matrix = (h(1) + 2*h(2))**2
end function
"""
        with tempfile.TemporaryDirectory(prefix="hepcat-native-mg-sum-") as temporary:
            path = Path(temporary)
            (path / "bridge.f90").write_text(source)
            library = path / ("fixture.dylib" if sys.platform == "darwin" else "fixture.so")
            mode = "-dynamiclib" if sys.platform == "darwin" else "-shared"
            result = subprocess.run([compiler, mode, "-fPIC", "-O3", str(path / "bridge.f90"),
                                     "-o", str(library)], text=True, capture_output=True, timeout=60)
            self.assertEqual(result.returncode, 0, result.stderr)
            reference = ctypes.CDLL(str(library))
            reference.hepcat_mg_evaluate_sum.argtypes = [ctypes.POINTER(ctypes.c_double),
                                                       ctypes.POINTER(ctypes.c_double)]
            answer = ctypes.c_double()
            reference.hepcat_mg_evaluate_sum((ctypes.c_double * 8)(), ctypes.byref(answer))
            self.assertEqual(answer.value, 20)


if __name__ == "__main__":
    unittest.main()
