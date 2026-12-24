#pragma once
#include "amp_expression.hpp"
#include "model.hpp"
#include <array>
#include <filesystem>
#include <string>
#include <vector>

namespace hepcat::sm_loop {
// Exact four-leg coefficient per adjoint delta. Incoming G,G with the
// first along +z, outgoing pair in the xz plane. For G X -> G Y use
// the physical channel key GXGY (e.g. GZGh or GW+GW+). The angle is
// measured between the two gluons in this case. The labels x,y and
// t,y use common transverse axes. L is longitudinal, h is scalar and
// q inserts the incoming momentum divided by its absolute energy.
struct fusion_formula {
    amp_expression box,higgs,axial,amplitude;
};
fusion_formula sew_gluon_fusion(const model&,const std::string& daughters,
                                const std::string& polarizations);
std::array<std::string,4> fusion_axes(const std::string& daughters);
void write_gluon_fusion_spinas(const model&,const std::filesystem::path&);
} // namespace hepcat::sm_loop
