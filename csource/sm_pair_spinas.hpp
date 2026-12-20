#pragma once
#include "sm_massive_pair.hpp"
#include <filesystem>

namespace hepcat::sm_loop {

// Choose the spin sums from the masses in the supplied parameter set.
// With both masses nonzero, the linked project supplies the photonic
// correction. A matching elementary model adds the weak correction
// at fixed kinematics, including closed fermion loops. The combined
// inclusive rate still contains only the Born, photonic and closed
// fermion terms.
void write_pair_spinas(const model&,const std::string& beam,const std::string& field,
                       const std::filesystem::path& directory,ew_inputs);

// Export a fixed choice of process and inputs. The emitted Born and real
// kernels need only SPINAS and HEPCAT kernel headers. The optional virtual
// amplitude and inclusive rate link the regulated integral provider.
void write_pair_spinas(const massive_pair_formula&,const model&,
                       const std::filesystem::path& directory,ew_inputs);
} // namespace hepcat::sm_loop
