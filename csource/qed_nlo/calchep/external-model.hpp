#pragma once
// Fixed-order matrix elements for HEPCAT's CalcHEP numerical interface.
// A session has a fixed incoming state and one phase space. The integration
// weight already includes the initial average and all symmetry factors.
#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <stdexcept>
#include <string>

#include "qed_nlo.hpp"

using ldouble = double;

namespace native_export {
struct Channel {
  std::string model_dir;
  std::string legs;
  int mode;
  double mass, energy, inverse_alpha, angle_cut, profile;

  Channel() {
    std::ifstream card("channel.dat");
    if (!(card >> legs >> mode >> mass >> energy >> inverse_alpha >> angle_cut >> profile) ||
        !std::getline(card >> std::ws, model_dir) ||
        legs.size() < 4 || legs.size() > 7 || legs.find_first_not_of("eEa") != std::string::npos ||
        mode < 0 || mode > 5 || mode == 3 || legs.size() + (mode == 2) != HEPCAT_QED_LEGS) {
      std::fprintf(stderr, "Invalid channel.dat. Start n_calchep in its own directory.\n");
      std::exit(EXIT_FAILURE);
    }
  }

  char type(std::size_t i) const { return i < legs.size() ? legs[i] : 'a'; }
};

inline const Channel& channel() {
  static const Channel c;
  return c;
}

struct Process {
  static constexpr std::size_t leg_count = HEPCAT_QED_LEGS;
  static constexpr std::size_t parameter_count = 1;
  static std::array<unsigned, 2> incoming_legs() { return {0, 1}; }
  using Parameters = std::array<std::complex<double>, parameter_count>;
  using Momenta = std::array<std::array<double, 4>, leg_count>;

  Process() = default;
  explicit Process(const Parameters& parameters) { set_parameters(parameters); }
  void set_parameters(const Parameters& parameters) {
    const double m = channel().mass;
    if (std::abs(parameters[0].real() - m) > 1e-12 * m)
      throw std::invalid_argument("To change the electron mass, export a new fixed-energy session.");
  }
  std::array<double, leg_count> masses() const {
    const auto& c = channel();
    std::array<double, leg_count> m{};
    for (std::size_t leg = 0; leg < leg_count; ++leg)
      if (c.type(leg) != 'a') m[leg] = c.mass;
    return m;
  }

  void set_momenta(const Momenta& p) {
    const auto& c = channel();
    // CalcHEP calls masses() while initializing a session. Defer loop
    // setup until the first genuine integration point.
    static const int status = hepcat_nlo_init(c.model_dir.c_str(), c.legs.c_str(),
        c.mass, c.energy, c.inverse_alpha, c.angle_cut, c.profile);
    if (status != 0) {
      std::fprintf(stderr, "HEPCAT failed to initialize %s. %s\n", c.legs.c_str(), hepcat_nlo_error());
      std::exit(EXIT_FAILURE);
    }
    std::array<double, 4 * leg_count> physical;
    for (std::size_t i = 0; i < leg_count; ++i)
      std::copy(p[i].begin(), p[i].end(), physical.begin() + 4 * i);
    struct Counter {
      unsigned long long evaluations = 0;
      ~Counter() { std::fprintf(stderr, "HEPCAT evaluations: %llu\n", evaluations); }
    };
    static Counter calls;
    ++calls.evaluations;
    weight = hepcat_nlo_weight(c.mode, physical.data());
    if (!std::isfinite(weight)) {
      std::fprintf(stderr, "HEPCAT failed for %s, mode %d. %s\n", c.legs.c_str(), c.mode, hepcat_nlo_error());
      for (const auto& k : p)
        std::fprintf(stderr, "%.17g %.17g %.17g %.17g\n", k[0], k[1], k[2], k[3]);
      std::exit(EXIT_FAILURE);
    }
  }
  double amp2() const { return weight; }

private:
  double weight = 0;
};
} // namespace native_export
