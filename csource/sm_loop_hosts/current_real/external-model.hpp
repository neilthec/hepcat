#pragma once
// Inclusive or jet-resolved real QCD correction on full three-body phase space.
#include <array>
#include <cmath>
#include <complex>
#include <fstream>
#include <stdexcept>

#include "point.hpp"

using ldouble = double;
extern "C" double hepcat_current_real(double x1, double x2, double born, double mass,
                                      double alpha_s, double cut, int piece);

namespace native_export {
struct Process {
  static constexpr std::size_t leg_count = 4;
  static constexpr std::size_t parameter_count = 1;
  static std::array<unsigned, 1> incoming_legs() { return {0}; }
  using Parameters = std::array<std::complex<double>, parameter_count>;
  using Momenta = std::array<std::array<double, 4>, leg_count>;
  double born, mass, alpha_s, cut, x1, x2;
  int piece;

  Process() {
    std::ifstream data("weight.dat");
    if (!(data >> born >> mass >> alpha_s >> cut >> piece) || mass != current::mass)
      throw std::invalid_argument("Missing or inconsistent HEPCAT real-emission parameters.");
  }
  explicit Process(const Parameters& p) : Process() { set_parameters(p); }
  void set_parameters(const Parameters& p) {
    if (std::abs(p[0] - current::mass) > 1e-12 * current::mass)
      throw std::invalid_argument("Re-export the real HEPCAT weight for this mass.");
  }
  std::array<double, leg_count> masses() const { return {current::mass, 0., 0., 0.}; }
  void set_momenta(const Momenta& p) {
    // Energy fractions in the parent rest frame.
    const auto fraction = [&](int i) {
      return 2*(p[0][0]*p[i][0]-p[0][1]*p[i][1]-p[0][2]*p[i][2]-p[0][3]*p[i][3])/(mass*mass);
    };
    x1 = fraction(1);
    x2 = fraction(2);
  }
  double amp2() const {
    const double value = hepcat_current_real(x1,x2,born,mass,alpha_s,cut,piece);
    return piece == 1 ? value : -value;
  }
};
} // namespace native_export
