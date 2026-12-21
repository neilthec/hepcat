#pragma once
#include "sm_closed_pair.hpp"
#include <filesystem>

namespace hepcat::sm_loop {
void write_closed_pair_spinas(const model&,const std::filesystem::path&);
} // namespace hepcat::sm_loop
