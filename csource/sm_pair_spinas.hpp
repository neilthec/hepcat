#pragma once
#include "sm_massive_pair.hpp"
#include <filesystem>

namespace hepcat::sm_loop {

// Choose the spin sums from the masses in the supplied parameter set.
// With both masses nonzero, the linked project supplies the photonic
// correction. A matching elementary model enables closed fermion loops
// and two views of weak products joining the fermion lines, with or
// without terms that cancel a denominator. Only the photonic and
// closed fermion terms enter the combined inclusive rate.
void write_pair_spinas(const model&,const std::string& beam,const std::string& field,
                       const std::filesystem::path& directory,ew_inputs);

// Export a fixed choice of process and inputs. The emitted Born and real
// kernels need only SPINAS and HEPCAT kernel headers. The optional virtual
// amplitude and inclusive rate link the regulated integral provider.
void write_pair_spinas(const massive_pair_formula&,const model&,
                       const std::filesystem::path& directory,ew_inputs);
} // namespace hepcat::sm_loop
