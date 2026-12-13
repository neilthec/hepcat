// Write frozen helicity predictions and common on-shell momenta for independent
// CalcHEP and MadGraph comparisons. Output is streamed, one phase point at a
// time.
#include "amplitude.hpp"
#include "transverse-polarizations.hpp"
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>

using namespace hepcat;
using namespace hepcat::validation;
namespace fs = std::filesystem;

int main(int argc, char **argv) try {
  if (argc != 13)
    throw std::invalid_argument("Usage: predict CHECKOUT OUTDIR COUNT "
                                "FIRST_SEED BASIS_SEED WORKERS LEG1 ... LEG6");
  const fs::path root = argv[1], output = argv[2];
  const std::size_t count = std::stoull(argv[3]),
                    workers = std::stoull(argv[6]);
  const std::uint64_t first = std::stoull(argv[4]),
                      basis = std::stoull(argv[5]);
  if (!count || !workers || first + count < first)
    throw std::invalid_argument("invalid point range or worker count");
  if (!fs::create_directories(output))
    throw std::invalid_argument("prediction directory already exists");
  std::vector<std::string> legs(argv + 7, argv + 13);
  const model vertices(root / "models", 1, "SM"),
      lower(root / "models", 2, "SM", legs.size() - 1);
  amplitude process(legs, vertices, lower);
  ordered_shift_evaluator evaluate(process, {}, workers);
  const auto numeric = model_parameters(vertices);
  std::vector<real> masses;
  std::vector<int> pdgs;
  std::map<int, int> identical;
  real norm = 1;
  std::vector<std::size_t> vectors;
  for (std::size_t leg = 0; leg < legs.size(); ++leg) {
    const auto &particle = vertices.particle(legs[leg]);
    if (particle.spin2 != 0 && particle.spin2 != 2)
      throw std::invalid_argument("pilot requires bosons");
    if (particle.spin2 == 2)
      vectors.push_back(leg);
    masses.push_back(numeric.at(particle.mass).real());
    int pdg = particle.pdg * (legs[leg] == particle.name ? 1 : -1);
    if (leg >= 2 && particle.name != particle.antiname)
      pdg = -pdg;
    pdgs.push_back(pdg);
    if (leg < 2)
      norm /= 1 + particle.spin2;
    else
      norm /= ++identical[pdg];
  }
  auto file = [&](const char *name) {
    std::ofstream f(output / name);
    f.exceptions(std::ios::badbit | std::ios::failbit);
    f << std::setprecision(std::numeric_limits<real>::max_digits10);
    return f;
  };
  auto metadata = file("metadata.tsv"), points = file("points.tsv"),
       predictions = file("fixed.tsv");
  metadata << "normalization" << '\t' << norm << "\nfirst_seed\t" << first
           << "\npoints\t" << count << "\nbasis_seed\t" << basis
           << "\nchannels\t" << evaluate.channels() << '\n';
  for (std::size_t k = 0; k < legs.size(); ++k)
    metadata << "leg\t" << legs[k] << '\t' << pdgs[k] << '\t' << masses[k]
             << '\t' << vertices.particle(legs[k]).spin2 << '\n';
  for (const auto *list : {&vertices.variables(), &vertices.functions()})
    for (const auto &p : *list) {
      const auto v = numeric.at(vertices.algebra().format(p.symbol));
      if (v.imag() == 0)
        metadata << "parameter\t" << p.name << '\t' << v.real() << '\n';
    }
  for (const auto &par : vertices.variables()) {
    const auto symbol = vertices.algebra().format(par.symbol);
    metadata << "input\t" << par.name << '\t' << numeric.at(symbol).real()
             << '\n';
    if (std::any_of(vertices.particles().begin(), vertices.particles().end(),
                    [&](const auto &leg) { return leg.mass == symbol; }))
      metadata << "massinput\t" << par.name << '\n';
  }
  metadata.close();
  for (std::size_t i = 0; i < count; ++i) {
    const auto seed = first + i;
    const auto p = sample_point(masses, seed);
    const auto tensor =
        transverse_polarizations(evaluate, p, vectors, basis + seed);
    points << seed;
    for (std::size_t k = 0; k < legs.size(); ++k)
      for (auto component : p.momenta[k])
        points << '\t' << (k < 2 ? component : -component);
    points << '\n';
    predictions << seed;
    for (const auto v : tensor.amplitudes)
      predictions << '\t' << std::norm(v);
    predictions << '\n';
  }
  predictions.close();
  points.close();
  auto receipt = file("FROZEN");
  receipt << count << '\t' << first << '\t' << basis << '\n';
  receipt.close();
  return 0;
} catch (const std::exception &e) {
  std::cerr << e.what() << '\n';
  return 1;
}
