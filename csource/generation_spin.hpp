#pragma once
#include "reduce.hpp"

namespace hepcat::generation {
// Estimate how many summands open when sewing one leg of a model expression.
double open_spin_terms(const Algebra&, Id expression, int model_slot);

// Sew opposite little-group indices for one internal on-shell line. Identical
// indices at an endpoint are symmetrized, including their factorial weight.
Id sew_spin(Algebra&, Id expression, Id momentum, Id mass, int twice_spin);
// Use the massive-vector polarization projector away from its pole for
// vector currents (one angle and one square on each side of the line).
Id sew_vector_current(Algebra&, Id expression, Id momentum, Id mass, Id inverse_propagator);
// Keep each metric and longitudinal pair together until all factors of
// the original product have been included.
std::vector<Id> sew_vector_terms(Algebra&, Id expr, Id momentum, Id mass, Id inverse_propagator);

// Reuse individual projections when two different open sums share only
// part of their spinor products. A cache belongs to exactly one cut.
struct vector_projection_cache {
    Algebra& a;
    Id momentum, mass, inverse_propagator;
    std::map<std::vector<Id>, Id> values;
    std::size_t hits{};
    std::vector<Id> project(Id expression);
};

// Contract an internal null state, including little-group balanced rational
// lower amplitudes. A reference continuation is needed only for remaining
// ratios between internal spinor components.
Id sew_null_spin(Algebra&, Id expression, Id internal, const std::vector<int>& external_null,
                 bool replace_reference);
Id sew_weyl_current(Algebra&, Id expression, Id internal,
                    const std::vector<int>& external_null, bool replace_reference);

// Compare complementary three-null branches on the exact four-particle
// momentum-conservation variety. Return their common continuation if certified.
std::optional<Id> common_four_null_continuation(Algebra&, Id branch_a, Id branch_b);
} // namespace hepcat::generation
