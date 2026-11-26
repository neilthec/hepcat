#pragma once
#include "reduce.hpp"

namespace hepcat {
class amplitude;
class model;
struct factorization_report;

// Reconstruct local single-pole numerators from constructive lower-point products.
std::optional<Id> massive_local_poles(Algebra &, const amplitude &, const model &, factorization_report &);
std::optional<Id> fermion_radiation_poles(Algebra &, const amplitude &, const model &, factorization_report &);
std::optional<Id> fermion_local_poles(Algebra &, const amplitude &, const model &, factorization_report &);
} // namespace hepcat
