#pragma once
#include "model.hpp"
#include "spinas_export.hpp"

namespace hepcat::sm_loop {
// The four inputs have their physical orientation, beams first.
// Emit all physical helicities of the extra photon or gluon.
spinas_project write_real_emission(const model&,const std::vector<std::string>&,
                                   const std::string&,const std::filesystem::path&);
}
