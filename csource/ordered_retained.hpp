#pragma once
#include "pole_fit.hpp"

namespace hepcat {
enum class retained_basis { sewn, expanded, linear_remainders, mass_regular, quadratic_remainders, compact_expanded, shared_brackets, polynomial_remainders, whole_products };

// Brackets common to every nonzero color-projected sewn residue. Their
// endpoints are fixed under the same transverse shift as the original cut.
struct ordered_spin_factor {
    Id expression;
    std::vector<int> remaining;
};
std::optional<ordered_spin_factor> shared_shift_factor(Algebra &, const std::vector<pole_fit::cut> &,
                                                      const std::vector<int> &spins, const std::vector<int> &weights);

std::vector<pole_fit::tensor> ordered_polarization_words(Algebra&, const std::vector<int>& spins,
                                                        const std::vector<int>& weights, int degree);

std::optional<Id> fit_ordered_polarization_masses(
    Algebra&, const pole_fit::cut&, Id, const std::vector<pole_fit::tensor>&, const std::set<Id>& masses,
    Id unit, int spinor_pairs, pole_fit::parameter_grid&, const pole_fit::samples&, factorization_report&,
    const std::vector<int>& spins);

bool ordered_cubic_boundary(Algebra&, Id, const std::vector<int>&, const std::vector<pole_fit::cut>&);
// On-shell maximal cuts supply a factored numerator basis. The single-cut
// products fix its coefficients, including all relative signs.
std::vector<Id> ordered_cubic_candidates(Algebra&, const amplitude&, const model&,
    const std::vector<pole_fit::cut>&, const std::vector<int>& vectors, const std::vector<int>& weights,
    const std::vector<int>& spectators, bool cyclic, const pole_fit::samples& controls,
    const pole_fit::samples& audit, factorization_report&);

bool has_inverse_mass(const Algebra &, Id expression, Id mass);

// Construct progressively within the span of admissible terms of sewn amplitudes.
// Return no proposal if the sampled deficit lies outside that span.
std::optional<Id> fit_ordered_retained(Algebra &, const std::vector<pole_fit::cut> &, const std::vector<int> &,
                                       const std::vector<int> &, retained_basis basis, pole_fit::parameter_grid &,
                                       const pole_fit::samples &, const pole_fit::samples &,
                                       factorization_report &);
} // namespace hepcat
