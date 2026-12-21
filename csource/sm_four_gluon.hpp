#pragma once
#include "amp_expression.hpp"
#include "model.hpp"
#include <array>
#include <filesystem>

namespace hepcat::sm_loop {
// Multipliers of Tr(ijkl)+Tr(lkji), Tr(T^a T^b)=delta^{ab}/2.
// The double traces are folded into the three coefficients using SU(3).
struct four_gluon_term {
    amp_expression born,adjoint,quarks,local,loop;
};
inline constexpr std::array<const char*,3> four_gluon_order{"1234","1324","1243"};
std::array<four_gluon_term,3> sew_four_gluons(const model&,const std::string& spin);
void write_four_gluon_spinas(const model&,const std::filesystem::path&);
} // namespace hepcat::sm_loop
