#pragma once
#include "sm_ew_current.hpp"
#include "sm_decay_selection.hpp"
#include <filesystem>

namespace hepcat::sm_loop {

// Definite massless, left-handed daughter. Signed amplitudes with the
// analytic ordering f, anti(f), Z and with both outgoing momenta crossed.
struct neutral_decay_formula {
    neutral_formula current;
    amp_expression born,vertex,shift,loop;
};
neutral_decay_formula sew_neutral_decay(const model&,const std::string& field);

// All physical neutrino flavors from the elementary model. A nonzero
// mass or a second chirality requires the general massive-current path.
std::vector<std::string> neutral_daughters(const model&);
void write_neutral_decay_spinas(const model&,const std::filesystem::path& output);
} // namespace hepcat::sm_loop
