#pragma once
#include "sm_ew.hpp"
#include <filesystem>
#include <string>

namespace hepcat::sm_loop {

// Lepton pair to W- W+. The generated SPINAS project evaluates the Born
// amplitude and its interferences with the linked virtual contributions.
// The charged and neutral open-end corrections retain their poles.
// The input scale can vary. Use the masses and charge of the supplied model.
void write_ww_spinas(const model&,const std::string& beam,
                     const std::filesystem::path& directory,ew_inputs);

namespace ww_spinas_detail {
// Products of elementary three-point couplings, including the Higgs end.
struct weights {
    long double mass,photon,left,right,charged,higgs;
};
weights tree_weights(const model&,const std::string& beam,ew_inputs);
} // namespace ww_spinas_detail
} // namespace hepcat::sm_loop
