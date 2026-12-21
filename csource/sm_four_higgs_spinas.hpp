#pragma once
#include "sm_higgs_formula.hpp"
#include <filesystem>

namespace hepcat::sm_loop {
void write_four_higgs_spinas(const model&,const std::filesystem::path&);
} // namespace hepcat::sm_loop
