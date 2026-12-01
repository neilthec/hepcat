#pragma once
#include "model.hpp"
#include "validation_numeric.hpp"

namespace hepcat {

// Compact single-flavor QED reference amplitude. Each seed has its internal
// spins contracted. Its stabilizer and the external permutation signs are
// included in the symbolic orbit.
class qed_sewing_amplitude {
  public:
    amp_expression expanded() const;
    // Compile the seed once. At each point sum its signed permutations without
    // allocating the full symbolic expansion.
    std::function<validation::complex(const validation::point&)>
    evaluator(const validation::parameters&) const;
    std::string compact_expression() const;
    std::size_t orbit_count() const { return orbits_; }
    std::size_t labeled_sewings() const { return sewings_; }

  private:
    std::shared_ptr<const Algebra> arena_;
    std::uint32_t root_;
    std::vector<std::string> masses_;
    std::size_t orbits_, sewings_;
    qed_sewing_amplitude(std::shared_ptr<const Algebra>, std::uint32_t,
                         std::vector<std::string>, std::size_t, std::size_t);
    friend qed_sewing_amplitude generate_qed_amitude(const std::vector<std::string>&,
                                                      const model&, generation_references);
};

// The reference block model has precisely two rows: the complete four-fermion
// amplitude and its photon emission numerator with open polarization spinors.
// A matching model is distributed in tests/reference-models/qed-sewing.
qed_sewing_amplitude generate_qed_amitude(const std::vector<std::string>& particles,
    const model& blocks, generation_references preference = generation_references::physical);
}
