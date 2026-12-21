#pragma once
#include "sm_static_moment.hpp"
#include <filesystem>

namespace hepcat::sm_loop {

// The external legs are an incoming column, a crossed outgoing row,
// and the photon k=p'-p. The spin rows/columns are independent complex
// spinors at these exceptional three-point kinematics.
struct static_current {
    amp_expression born,loop;
};
static_current static_spinors(const model&,const static_moment_formula&);
std::vector<std::string> static_charged_fields(const model&);
void write_static_spinas(const model&,const std::filesystem::path&);
} // namespace hepcat::sm_loop
