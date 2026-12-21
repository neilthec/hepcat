#pragma once
#include "spinas_export.hpp"

namespace hepcat::sm_loop {

// Real radiation from a charged lepton pair producing W- W+. Build both
// photon helicities from the elementary model and keep the massive spins open.
std::vector<spinas_component> sew_ww_real(const model& sm, const std::string& beam);

// Write the same two symbolic amplitudes and their numerical evaluator.
// Physical momenta in SPINAS are ordered lepton, antilepton, W-, W+, photon.
spinas_project write_ww_real_spinas(const model& sm, const std::string& beam,
                                   const std::filesystem::path& directory,
                                   spinas_export_options options = {});

} // namespace hepcat::sm_loop
