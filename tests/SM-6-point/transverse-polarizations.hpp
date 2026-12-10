// Recover physical massive vector helicities by polynomial interpolation. The
// three sampled states are generic coherent spinors, avoiding unsuitable
// exactly axial states of the all-line deformation. No reference amplitudes
// enter.
#pragma once
#include "ordered_shift.hpp"
#include "residue.hpp"
#include <algorithm>
#include <cmath>
#include <random>

namespace hepcat::validation {
struct vector_spin_tensor {
  std::vector<std::size_t> vector_legs;
  // Radix-three strides grow with vector_legs. Digits 0,1,2 give normalized
  // coefficients of |00>, (|01>+|10>)/sqrt(2), |11>, respectively.
  std::vector<complex> amplitudes;
};

struct coherent_triplet {
  using matrix = std::array<std::array<complex, 3>, 3>;
  std::array<spinor, 3> states;
  matrix inverse{};

  explicit coherent_triplet(std::mt19937_64 &random) {
    const real pi = std::acos(-1.L);
    auto phase = [&] {
      return std::polar(1.L,
                        2 * pi * std::generate_canonical<real, 48>(random));
    };
    // The first and last states lie near the two physical transverse columns.
    // This reduces cancellation when a transverse component is much smaller
    // than amplitudes containing one or more longitudinal polarizations.
    const real radius =
        0.08L + 0.08L * std::generate_canonical<real, 48>(random);
    states = {spinor{1, radius * phase()}, spinor{1, phase()},
              spinor{radius * phase(), 1}};
    matrix mixing{};
    for (std::size_t i = 0; i < 3; ++i) {
      auto &a = states[i][0];
      auto &b = states[i][1];
      const real norm = std::sqrt(std::norm(a) + std::norm(b));
      a /= norm;
      b /= norm;
      mixing[i] = {a * a, std::sqrt(2.L) * a * b, b * b};
      inverse[i][i] = 1;
    }
    for (int i = 0; i < 3; ++i) {
      int pivot = i;
      for (int j = i + 1; j < 3; ++j)
        if (std::abs(mixing[j][i]) > std::abs(mixing[pivot][i]))
          pivot = j;
      std::swap(mixing[i], mixing[pivot]);
      std::swap(inverse[i], inverse[pivot]);
      const auto d = mixing[i][i];
      if (std::abs(d) < 1e-5L)
        throw std::runtime_error("degenerate polarization basis");
      for (int k = 0; k < 3; ++k) {
        mixing[i][k] /= d;
        inverse[i][k] /= d;
      }
      for (int j = 0; j < 3; ++j)
        if (j != i) {
          const auto factor = mixing[j][i];
          for (int k = 0; k < 3; ++k) {
            mixing[j][k] -= factor * mixing[i][k];
            inverse[j][k] -= factor * inverse[i][k];
          }
        }
    }
  }
};

inline vector_spin_tensor transverse_polarizations(
    const ordered_shift_evaluator &amplitude, const point &phase,
    std::vector<std::size_t> vector_legs, std::uint64_t basis_seed) {
  point sample = phase;
  std::size_t states = 1;
  std::mt19937_64 random(basis_seed);
  std::vector<coherent_triplet> bases;
  for (auto leg : vector_legs) {
    if (leg >= phase.masses.size() || phase.masses[leg] <= 0)
      throw std::invalid_argument(
          "massive vector leg outside the input phase space");
    states *= 3;
    bases.emplace_back(random);
  }
  std::vector<complex> values(states);
  for (std::size_t slot = 0; slot < states; ++slot) {
    std::size_t index = slot;
    for (std::size_t k = 0; k < vector_legs.size(); ++k) {
      const std::size_t leg = vector_legs[k];
      const auto state = bases[k].states[index % 3];
      index /= 3;
      for (int c = 0; c < 2; ++c) {
        sample.angles[leg][c] = phase.angle_basis[leg][0][c] * state[0] +
                                phase.angle_basis[leg][1][c] * state[1];
        sample.squares[leg][c] = phase.square_basis[leg][0][c] * state[0] +
                                 phase.square_basis[leg][1][c] * state[1];
      }
    }
    for (unsigned attempt = 0;; ++attempt) {
      try {
        values[slot] = amplitude(sample, random());
        break;
      } catch (const residue_singular &) {
        if (attempt == 3)
          throw;
        // Retain the physical point and coherent polarization. Only the
        // auxiliary conserved direction changes when two roots coincide.
      }
    }
  }
  for (std::size_t k = 0, stride = 1; k < vector_legs.size(); ++k, stride *= 3)
    for (std::size_t start = 0; start < states; start += 3 * stride)
      for (std::size_t i = start; i < start + stride; ++i) {
        const std::array<complex, 3> local{values[i], values[i + stride],
                                           values[i + 2 * stride]};
        for (int v = 0; v < 3; ++v) {
          values[i + v * stride] = 0;
          for (int s = 0; s < 3; ++s)
            values[i + v * stride] += bases[k].inverse[v][s] * local[s];
        }
      }
  return {std::move(vector_legs), std::move(values)};
}
} // namespace hepcat::validation
