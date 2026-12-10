#pragma once
#include "reduce.hpp"
#include <map>
#include <array>

namespace hepcat {
struct numerator_shell;
// Find an exact witness that every requested channel has two distinct simple
// poles under a conserved all-line transverse shift. Helicity weights select the fixed
// endpoint on null legs. An empty weight list requests a fully massive chart.
bool transverse_quadratic_channels(Algebra&, const std::vector<numerator_shell>&,
                                   const std::map<Id,mpq_class>& parameter_values,
                                   const std::vector<int>& fixed_chiralities = {});

// Numerical all-line recursion in a prime field on a conserved massive chart.
// Each pair is (PropDen, signed complete lower product including that pole).
// Only the first entry of the returned vector is a reconstruction. Later entries
// are independently supplied expressions evaluated at the unshifted point.
// Select a second direction to check the assumption of a vanishing boundary.
std::vector<std::uint64_t> transverse_residue_chart(
    const Algebra&, const std::vector<std::pair<Id,Id>>& signed_channels,
    const std::vector<Id>& unshifted_probes, std::size_t sample, std::size_t direction,
    const std::map<Id,mpq_class>& parameter_values, std::size_t field = 0);

// Rows contain the coefficients of powers above E^energy_bound, one column
// per expression. Kinematics and normalized coherent spin states vary with
// the sample index. Entries are exact rationals in independent field components.
std::vector<std::vector<mpq_class>>
high_energy_chart_rows(const Algebra& algebra, const std::vector<Id>& expressions, int energy_bound,
                       std::size_t sample, const std::map<Id, mpq_class>& parameter_values = {});

struct energy_chart_validation {
    bool passes;
    std::size_t spin_states;
    bool exhaustive_spin;
};
// For a polynomial in the external coherent spin coordinates, test a grid
// large enough to certify every spin coefficient at this fixed-angle direction.
// If its tensor-product grid exceeds the limit, use one generic spin projection.
energy_chart_validation high_energy_validate_chart(const Algebra&, Id expression, int bound,
                                                   std::size_t sample,
                                                   const std::map<Id, mpq_class>& parameter_values,
                                                   std::size_t max_spin_states = 128);
// Test cancellation at every finite pole on one conserved polynomial deformation.
struct regular_chart_validation {
    bool polynomial;
    std::vector<bool> varied;
};
regular_chart_validation regularity_chart(const Algebra&, Id cleared_amplitude,
                                          const std::vector<Id>& probe_denominators, std::size_t sample,
                                          std::size_t pairing,
                                          const std::map<Id, mpq_class>& parameter_values = {});

// Signed values of several expressions on one conserved external chart, in
// the basis 1, sqrt(2), i, i*sqrt(2). Singular draws are reported to the caller.
std::vector<std::array<mpq_class, 4>> external_point_components(
    const Algebra&, const std::vector<Id>&, std::uint64_t, const std::map<Id, mpq_class>&);

// Compare each pair of signed (color-projected) expressions on the same
// ordinary conserved point, with external masses on shell and generic spins.
bool equal_at_external_point(const Algebra&, const std::vector<std::vector<Id>>& pairs,
                             std::uint64_t sample, const std::map<Id, mpq_class>& parameter_values);
} // namespace hepcat
