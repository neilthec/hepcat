// Re-evaluate only the requested physical helicities, using signed lower
// amplitudes at 160-bit precision and the original phase-space seeds. A
// component of -1 requests the complete squared spin sum.
#include "amplitude.hpp"
#include "ordered_shift.hpp"
#include "residue.hpp"
#include "validation_precision_parameters.hpp"
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <random>
#include <set>
#include <sstream>

namespace p = hepcat::validation::precision;
namespace fs = std::filesystem;
using namespace hepcat;
using namespace hepcat::validation;

struct projection {
  std::vector<std::size_t> vectors;
  std::vector<p::number> phases;
  std::vector<p::vector> spin;
  const precise_ordered_shift_evaluator &amp;
  const p::phase_point &point;
  std::mt19937_64 random;
  std::map<std::vector<unsigned>, p::number> samples;

  projection(const std::vector<std::size_t> &legs,
             const precise_ordered_shift_evaluator &evaluator,
             const p::phase_point &kinematics, std::uint64_t seed)
      : vectors(legs), spin(kinematics.masses.size()), amp(evaluator),
        point(kinematics), random(seed) {
    std::uniform_int_distribution<int> coordinate(1, 13);
    for (auto &s : spin) {
      const auto phase = p::number(
          complex{real(coordinate(random)), real(coordinate(random))});
      s = {p::number(complex{1}), phase};
    }
    for (auto leg : vectors)
      phases.push_back(spin[leg][1]);
  }

  p::number sample(const std::vector<unsigned> &slots) {
    if (auto found = samples.find(slots); found != samples.end())
      return found->second;
    const p::number one(complex{1});
    for (std::size_t j = 0; j < slots.size(); ++j) {
      const auto &u = phases[j];
      const p::vector states[] = {{one, p::number{}},
                                  {p::number{}, one},
                                  {one, u},
                                  {one, -u},
                                  {one, u + u}};
      spin[vectors[j]] = states[slots[j]];
    }
    for (int retry = 0; retry < 4; ++retry) {
      try {
        auto value = amp(point, spin, random());
        samples.emplace(slots, value);
        return value;
      } catch (const residue_singular &) {
        if (retry == 3)
          throw;
      }
    }
    throw std::logic_error("unreachable transverse projection");
  }

  p::number component(unsigned index, bool generic) {
    const p::number one(complex{1}), two(complex{2}), three(complex{3});
    const p::number half = two.reciprocal(), third = three.reciprocal();
    std::vector<unsigned> slots(vectors.size());
    auto project = [&](auto self, std::size_t j, unsigned state) -> p::number {
      if (j == slots.size())
        return sample(slots);
      auto term = [&](unsigned slot) {
        slots[j] = slot;
        return self(self, j + 1, state / 3);
      };
      // F(1,t) = A + sqrt(2) t B + t^2 C. Take coefficients of
      // each external vector separately. The three non-axial states
      // still span A,B,C if an axial state gives a singular shift.
      const auto digit = state % 3;
      if (!generic && digit != 1)
        return term(digit / 2);
      auto plus = term(2), minus = term(3);
      if (digit == 1)
        return (plus - minus) *
               (two * two.square_root() * phases[j]).reciprocal();
      auto twice = term(4);
      if (digit == 0)
        return plus + (minus - twice) * third;
      return (twice - plus + (minus - plus) * half) * third *
             phases[j].power(-2);
    };
    return project(project, 0, index);
  }

  p::number physical(unsigned index, bool full_sum) {
    if (!full_sum) {
      try {
        return component(index, false);
      } catch (const residue_singular &) {
        // Neither the kinematic point nor the requested spin changes.
      }
    }
    return component(index, true);
  }
};

int main(int argc, char **argv) try {
  if (argc != 5)
    throw std::invalid_argument("Usage: replay-transverse CHECKOUT FROZEN_DIR "
                                "REQUESTS.tsv PRECISE.tsv");
  const fs::path root = argv[1], folder = argv[2];
  std::ifstream metadata(folder / "metadata.tsv"),
      coordinates(folder / "points.tsv"), requests(argv[3]),
      frozen(folder / "FROZEN");
  std::size_t count = 0;
  std::uint64_t first = 0, basis = 0;
  if (!metadata || !coordinates || !requests ||
      !(frozen >> count >> first >> basis))
    throw std::runtime_error("missing frozen prediction inputs");
  std::vector<std::string> legs;
  std::vector<real> masses;
  std::vector<std::size_t> vectors;
  unsigned states = 1;
  for (std::string line; std::getline(metadata, line);) {
    std::istringstream row(line);
    std::string key, label;
    int pdg, spin;
    real mass;
    if (row >> key && key == "leg") {
      if (!(row >> label >> pdg >> mass >> spin) || (spin != 0 && spin != 2))
        throw std::runtime_error("invalid frozen particle list");
      if (spin == 2) {
        vectors.push_back(legs.size());
        states *= 3;
      }
      legs.push_back(label);
      masses.push_back(mass);
    }
  }
  if (legs.size() != 6)
    throw std::invalid_argument("expected six massive bosons");
  std::map<std::uint64_t, std::set<int>> pending;
  for (std::string line; std::getline(requests, line);) {
    std::uint64_t seed;
    int component;
    std::istringstream row(line);
    if (!(row >> seed >> component) || seed < first || seed - first >= count ||
        component < -1 || component >= static_cast<int>(states))
      throw std::invalid_argument("invalid replay request");
    pending[seed].insert(component);
  }
  model vertices(root / "models", 1, "SM"), lower(root / "models", 2, "SM", legs.size() - 1);
  amplitude process(legs, vertices, lower);
  precise_ordered_shift_evaluator evaluate(process);
  std::ofstream out(argv[4]);
  out.exceptions(std::ios::badbit | std::ios::failbit);
  std::ofstream momenta(std::string(argv[4]) + ".momenta"),
      parameters(std::string(argv[4]) + ".parameters");
  momenta.exceptions(std::ios::failbit | std::ios::badbit);
  parameters.exceptions(std::ios::failbit | std::ios::badbit);
  momenta << std::setprecision(54);
  parameters << std::setprecision(54);
  const auto model_inputs = precise_model_parameters(vertices);
  for (const auto *list : {&vertices.variables(), &vertices.functions()})
    for (const auto &entry : *list) {
      auto it = model_inputs.find(vertices.algebra().format(entry.symbol));
      if (it != model_inputs.end() && it->second.y == 0)
        parameters << entry.name << '\t' << it->second.x << '\n';
    }
  parameters.close();
  out << std::setprecision(std::numeric_limits<real>::max_digits10);
  for (std::string line; std::getline(coordinates, line);) {
    std::uint64_t seed;
    std::istringstream row(line);
    if (!(row >> seed))
      throw std::runtime_error("invalid frozen momentum row");
    auto found = pending.find(seed);
    if (found == pending.end())
      continue;
    auto point = sample_point(masses, seed);
    for (std::size_t leg = 0; leg < legs.size(); ++leg)
      for (auto x : point.momenta[leg]) {
        real stored;
        if (!(row >> stored) || stored != (leg < 2 ? x : -x))
          throw std::runtime_error(
              "phase-space seed did not reproduce the frozen input");
      }
    const auto phase = p::reconstruct(point, evaluate.masses());
    momenta << seed;
    for (std::size_t leg = 0; leg < legs.size(); ++leg)
      for (const auto &x : phase.momenta[leg])
        momenta << '\t' << p::scalar(leg < 2 ? x : -x, p::bits);
    momenta << '\n';
    projection spin(vectors, evaluate, phase, seed + basis);
    bool full = found->second.count(-1);
    std::set<int> slots = found->second;
    if (full)
      for (unsigned j = 0; j < states; ++j)
        slots.insert(j);
    p::scalar sum(0, p::bits);
    for (int j : slots)
      if (j >= 0) {
        auto v = spin.physical(j, full);
        p::scalar squared(v.x * v.x + v.y * v.y, p::bits);
        sum += squared;
        if (found->second.count(j))
          out << seed << '\t' << j << '\t' << p::narrow_real(squared) << '\n';
      }
    if (full)
      out << seed << "\t-1\t" << p::narrow_real(sum) << '\n';
    pending.erase(found);
  }
  if (!pending.empty())
    throw std::runtime_error("missing requested physical point");
  out.close();
  return 0;
} catch (const std::exception &e) {
  std::cerr << e.what() << '\n';
  return 1;
}
