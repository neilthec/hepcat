#pragma once
#include "amplitude.hpp"
#include "reduce.hpp"

namespace hepcat::validation_detail {
struct channel_obligation {
    numerator_shell shell;
    Id propagator, target;
    bool supplied, in_model;
};
struct cut_inventory {
    Id final;
    std::vector<channel_obligation> channels;
    std::vector<Id> other_denominators;
};
// Determine a constant normalization from one nonzero signed residue. The caller
// must still check the proposed amplitude on every channel and independent chart.
std::optional<mpq_class> residue_normalization(Algebra&, const amplitude&, const amp_expression&,
    const validation_parameter_points&, const std::vector<int>& color_representations);
// Denominator factors that do not describe an allowed physical channel in the
// displayed expression. A removable reference singularity is still reported.
std::vector<Id> nonphysical_factors(Algebra&, Id, const std::vector<numerator_shell>& allowed);
std::vector<numerator_shell> model_channel_shells(const model&, const std::vector<std::string>& particles);
// Physical locations supported by the sewing inputs, even when a complete
// lower-point catalog for an independent residue comparison is unavailable.
std::vector<numerator_shell> sewing_channel_shells(const model&, const std::vector<std::string>& particles);
// A frozen sewing result can be checked against a partial catalog without
// constructing it again. This screen contains no numerical or energy checks
// and cannot be mistaken for a successful full validation.
struct residue_screen {
    static validation_report run(amplitude&, const amp_expression&, const validation_options&);
};
std::vector<builtin_check> sewing_builtin_checks(const amplitude&, const amp_expression&, int energy_bound,
    const validation_parameter_points&, std::size_t samples_per_cut, std::size_t energy_directions,
    std::size_t sample_offset, const std::vector<int>& color_representations, std::size_t workers,
    const std::vector<numerator_shell>& unavailable, bool residues_only = false);
bool has_nonpropagator_denominator(Algebra&, Id);
cut_inventory validation_inventory(Algebra&, const amplitude&, const amp_expression&, bool include_diagrams = true);
// Test cancellation of additional kinematic denominators on conserved charts.
check_outcome locality_status(Algebra&, const cut_inventory&, const validation_parameter_points&,
                              std::size_t sample_offset);
} // namespace hepcat::validation_detail
