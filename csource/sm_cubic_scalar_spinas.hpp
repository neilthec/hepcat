#pragma once
#include "sm_higgs_formula.hpp"
#include <filesystem>
namespace hepcat::sm_loop {
// Export the scalar coefficient at three equal poles, with the signed
// tree, proper vertex, on-shell subtraction and their symbolic sum.
void write_cubic_scalar_spinas(const model&,const std::filesystem::path&);
} // namespace hepcat::sm_loop
