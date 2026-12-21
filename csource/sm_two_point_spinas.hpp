#pragma once

#include "amp_expression.hpp"
#include <filesystem>

namespace hepcat {
class model;
namespace sm_loop {
// Use a field and coefficient, for example "e.L", "AZ.finite", "GG.total".
// Mixed products require a successful exact spin or color cancellation.
amp_expression two_point_formula(const model&,const std::string& label);

// Linked model-1 SPINAS client plus symbolic coefficients in TeX and Wolfram.
void write_two_point_spinas(const model&,const std::filesystem::path& output);
} // namespace sm_loop
} // namespace hepcat
