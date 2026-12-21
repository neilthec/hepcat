#pragma once
#include "sm_decay_current.hpp"
#include <filesystem>

namespace hepcat::sm_loop {
// A linked decay project. Writes one coefficient per spin and order.
void write_decay_current_spinas(const model&,const std::filesystem::path&);
} // namespace hepcat::sm_loop
