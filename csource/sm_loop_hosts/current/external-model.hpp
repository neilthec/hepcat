#pragma once
// A fixed, inclusive rate on the two-body mass shell. No event weight
// at a specified resolved-parton configuration is defined by this export.
#include <array>
#include <cmath>
#include <complex>
#include <stdexcept>

#include "point.hpp"

using ldouble = double;

namespace native_export {
struct Process {
  static constexpr std::size_t leg_count = 3;
  static constexpr std::size_t parameter_count = 1;
  static std::array<unsigned, 1> incoming_legs() { return {0}; }
  using Parameters = std::array<std::complex<double>, parameter_count>;
  using Momenta = std::array<std::array<double, 4>, leg_count>;

  Process() = default;
  explicit Process(const Parameters& p) { set_parameters(p); }
  void set_parameters(const Parameters& p) {
    if (std::abs(p[0] - current::mass) > 1e-12 * current::mass)
      throw std::invalid_argument("Re-export the inclusive HEPCAT weight for this mass.");
  }
  std::array<double, leg_count> masses() const { return {current::mass, 0., 0.}; }
  void set_momenta(const Momenta& p) {
    const auto& k = p[0];
    const double s = k[0]*k[0] - k[1]*k[1] - k[2]*k[2] - k[3]*k[3];
    if (!std::isfinite(s) || std::abs(s/(current::mass*current::mass) - 1.) > 1e-8)
      throw std::invalid_argument("Incoming current is outside the exported mass shell.");
  }
  double amp2() const { return current::squared; }
};
} // namespace native_export
