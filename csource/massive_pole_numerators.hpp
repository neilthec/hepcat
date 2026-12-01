#pragma once
#include "reduce.hpp"

namespace hepcat {
class amplitude;
class model;
struct factorization_report;
namespace validation_detail { struct cut_inventory; }

// Reconstruct radiation from four fermions with a massive spectator for each color coefficient.
std::optional<Id> color_radiation_poles(Algebra &, const amplitude &, const model &,
    const validation_detail::cut_inventory &, const std::vector<int> &colors, factorization_report &);

// Reconstruct local single-pole numerators from constructive lower-point products.
std::optional<Id> massive_local_poles(Algebra &, const amplitude &, const model &, factorization_report &);
std::optional<Id> fermion_radiation_poles(Algebra &, const amplitude &, const model &, factorization_report &);
std::optional<Id> fermion_vector_polarization_poles(Algebra &, const amplitude &, const model &, factorization_report &);
std::optional<Id> fermion_local_poles(Algebra &, const amplitude &, const model &, factorization_report &);
} // namespace hepcat
