#pragma once

#include "amp_expression.hpp"
#include "reduce.hpp"
#include <stdexcept>
#include <array>

namespace hepcat {

// A singular sample may be retried on the same cut branch. An unsupported
// input cannot be declared regular or assigned a zero residue.
struct residue_singular : std::runtime_error {
    using runtime_error::runtime_error;
};
struct reconstruction_unresolved : std::runtime_error {
    using std::runtime_error::runtime_error;
};
struct residue_unsupported : reconstruction_unresolved {
    using reconstruction_unresolved::reconstruction_unresolved;
};

// Return one exact linear constraint across all expressions. External masses
// must already be declared in algebra. Independent sample indices vary the
// external spin states, little-group scales, kinematics and scalar parameters.
// No contour factor or sewing sign is included here.
std::vector<mpq_class> residue_sample(const Algebra&, const numerator_shell&, const std::vector<Id>&, std::size_t);
std::vector<mpq_class> residue_sample(const Algebra& algebra, const numerator_shell& channel,
                                      const std::vector<Id>& expressions, std::size_t sample,
                                      const std::map<Id, mpq_class>& parameters);

// Same projected row reduced modulo the proposal prime, for fitting local tensors.
std::vector<std::uint32_t> modular_residue_sample(const Algebra &, const numerator_shell &,
                                                  const std::vector<Id> &, std::size_t,
                                                  const std::map<Id, mpq_class> &);

// Independent verification compares all coefficients in Q(sqrt(2),i).
std::vector<std::array<mpq_class, 4>> residue_components(const Algebra&, const numerator_shell&,
                                                         const std::vector<Id>& expressions,
                                                         std::size_t sample,
                                                         const std::map<Id, mpq_class>& parameters);

} // namespace hepcat
