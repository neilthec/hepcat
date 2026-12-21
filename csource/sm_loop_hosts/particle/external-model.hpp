#pragma once
#include "weight.h"
#include <algorithm>
#include <array>
#include <complex>
#include <stdexcept>

using ldouble = double;

namespace native_export {
struct Process {
  static constexpr std::size_t leg_count = sizeof(hc_m)/sizeof(*hc_m), parameter_count = leg_count;
#ifdef HC_DECAY
  static std::array<unsigned, 1> incoming_legs() { return {0}; }
#else
  static std::array<unsigned, 2> incoming_legs() { return {0, 1}; }
#endif
  using Parameters = std::array<std::complex<double>, parameter_count>;
  using Momenta = std::array<std::array<double, 4>, leg_count>;

  Process() = default;
  explicit Process(const Parameters& values) { set_parameters(values); }
  void set_parameters(const Parameters& values) {
    for (unsigned i=0; i<parameter_count; ++i)
      if (std::abs(values[i].real() - hc_m[i]) > 1e-12 * hc_m[i])
        throw std::invalid_argument("Re-export HEPCAT for these masses.");
  }
  std::array<double, leg_count> masses() const {
    std::array<double,leg_count> m;
    std::copy_n(hc_m,leg_count,m.begin());
    return m;
  }
  void set_momenta(const Momenta& p) {
    std::array<double, 4*leg_count> point;
    for (unsigned i=0; i<leg_count; ++i)
      std::copy(p[i].begin(), p[i].end(), point.begin() + 4*i);
    weight = event_weight(point.data());
  }
  double amp2() const { return weight; }
private:
  double weight = 0.;
};
} // namespace native_export
