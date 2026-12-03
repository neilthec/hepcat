#pragma once
#include "residue.hpp"

namespace hepcat {
class amplitude;
class model;
struct factorization_report;
// Ordered matching of lower-point residues with a vanishing transverse boundary.
struct ordered_basis_exhausted : residue_unsupported {
    using residue_unsupported::residue_unsupported;
};
struct ordered_result {
    Id retained_sum, reduced;
};
enum class ordered_search { usual, primary, polarizations, cyclic_presentation };
ordered_result ordered_residue_reconstruction(Algebra &, const amplitude &, const model &,
                                              factorization_report &, ordered_search search = ordered_search::usual, bool require_physical_poles = false,
                                              bool prefer_physical_poles = false);
} // namespace hepcat
