#pragma once

#include "model.hpp"

namespace hepcat {

// Keep the traditional family representative unless a physical beam
// pair is requested. Inspect the returned legs before using a crossing.
enum class loop_order { canonical, initial_pair };

// Representative symbolic projections of an elementary SM one-loop family.
// Supply bare all-incoming species. A and G leave helicities unspecified.
// An empty list denotes a four-point single-adjoint color exclusion.
// Unsupported inputs throw. No projection stands in for a spin sum.
std::vector<std::string> sm_loop_selectors(const model&,
                                           const std::vector<std::string>& all_incoming,
                                           loop_order = loop_order::canonical);

// The same projections first, then the other supported coupling and color
// components for those spin choices. Keep distinct color tensors coherent.
// A total already includes its component terms.
std::vector<std::string> sm_loop_all_projections(const model&,
                                                const std::vector<std::string>& all_incoming,
                                                loop_order = loop_order::canonical);

// The actual order of the projected formula, in the all-incoming convention.
// A decay current crosses both daughters. The caller can inspect these
// labels without permuting the helicity state or continuing its momenta.
std::vector<std::string> sm_loop_formula_legs(const model&,
                                             const std::vector<std::string>& all_incoming,
                                             const std::string& selector,
                                             loop_order = loop_order::canonical);

} // namespace hepcat
