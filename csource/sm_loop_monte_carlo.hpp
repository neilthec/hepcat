#pragma once
#include "sm_loop_selectors.hpp"
#include <filesystem>
#include <string>
#include <vector>

namespace hepcat {
class model;
namespace sm_loop {
// Physical order used by the default host. Empty if unavailable.
std::vector<std::string> integration_legs(const model&, const std::vector<std::string>& incoming,
                                          loop_order = loop_order::canonical);

// Call after writing the associated particle-list SPINAS project.
// A finite observable gets a host launcher. An unavailable observable
// gets a machine-readable explanation, never an unregulated cross section.
void write_monte_carlo(const model&, const std::vector<std::string>& incoming,
                       const std::filesystem::path& spinas_dir, loop_order = loop_order::canonical);
}
}
