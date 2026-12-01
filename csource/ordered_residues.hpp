#pragma once
#include "reduce.hpp"

namespace hepcat {
class amplitude;
class model;
struct factorization_report;
// Ordered matching of lower-point residues with a vanishing transverse boundary.
struct ordered_result {
    Id retained_sum, reduced;
};
ordered_result ordered_residue_reconstruction(Algebra &, const amplitude &, const model &,
                                              factorization_report &);
} // namespace hepcat
