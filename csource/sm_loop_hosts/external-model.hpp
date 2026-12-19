#pragma once
// The HEPCAT provider gives the full spin and color sum. For an on-shell
// spin-zero particle decaying to two particles it is independent of angles.
// "point.hpp" belongs to a single mass and coupling point, made by run.py.
#include <array>
#include <cmath>
#include <complex>
#include <stdexcept>

#include "point.hpp"

using ldouble = double;

namespace native_export {
struct Process {
  static constexpr std::size_t leg_count = 3;
  static constexpr std::size_t parameter_count = 2;
  static std::array<unsigned, 1> incoming_legs() { return {0}; }
  using Parameters = std::array<std::complex<double>, parameter_count>;
  using Momenta = std::array<std::array<double, 4>, leg_count>;

  Process() = default;
  explicit Process(const Parameters& p) { set_parameters(p); }

  void set_parameters(const Parameters& p) {
    if (std::abs(p[0].real() - decay_point::mh) > 1e-12 * decay_point::mh ||
        std::abs(p[1].real() - decay_point::mz) > 1e-12 * decay_point::mz)
      throw std::invalid_argument("Re-export the HEPCAT weight for these masses.");
  }
  std::array<double, leg_count> masses() const {
    return {decay_point::mh, decay_point::has_z ? decay_point::mz : 0., 0.};
  }
  void set_momenta(const Momenta& p) {
    const auto& k = p[0];
    const double s = k[0]*k[0] - k[1]*k[1] - k[2]*k[2] - k[3]*k[3];
    const double target = decay_point::mh * decay_point::mh;
    if (!std::isfinite(s) || std::abs(s-target) > 1e-8 * target)
      throw std::invalid_argument("Incoming particle is outside the exported mass shell.");
  }
  double amp2() const {
    // CalcHEP provides the flux and the labeled phase-space measure.
    return decay_point::squared / (decay_point::has_z ? 1. : 2.);
  }
};
} // namespace native_export
