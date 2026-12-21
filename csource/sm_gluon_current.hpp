#pragma once
#include "sm_gluon_fusion.hpp"

namespace hepcat::sm_loop {
// Three adjoint labels in external order. The last component multiplies
// f^{abc} itself. All phases are included in the amplitudes.
struct gluon_current_formula {
    amp_expression symmetric,antisymmetric,box,joined;
};
gluon_current_formula sew_gluon_current(const model&,const std::string& daughters,
                                       const std::string& polarizations);
void write_gluon_current_spinas(const model&,const std::filesystem::path&);
} // namespace hepcat::sm_loop
