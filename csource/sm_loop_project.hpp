#pragma once
#include "sm_loop_selectors.hpp"

#include <filesystem>
#include <string>
#include <vector>

namespace hepcat {
class model;

// The key identifies the primary SPINAS client. Within one model, equal
// groups emit identical numerical projects, possibly for several families.
// process.tsv is per request and must never be reused across processes.
std::string sm_loop_project_key(const model&, const std::vector<std::string>& all_incoming,
                                   loop_order = loop_order::canonical);
std::string sm_loop_project_group(const model&, const std::vector<std::string>& all_incoming,
                                   loop_order = loop_order::canonical);

// Export the native model-1 client and any complementary channels. The
// caller supplies bare all-incoming labels in any order. process.tsv gives
// the canonical all-incoming legs for each projection. Numerical clients
// have their own physical crossing and spin conventions.
void write_sm_loop_project(const model&, const std::vector<std::string>& all_incoming,
                           const std::filesystem::path& directory, loop_order = loop_order::canonical);
} // namespace hepcat
