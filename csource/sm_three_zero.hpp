#pragma once
#include "amp_expression.hpp"
#include <array>
#include <filesystem>
#include <optional>
#include <string>
#include <vector>

namespace hepcat {
class model;
namespace sm_loop {
using cubic_legs=std::array<std::string,3>;
enum class exclusion {
    none, single_adjoint, massless_exchange, reversed_trace,
    equal_mass_exchange, scalar_exchange, symmetric_vector_triple, neutral_charge
};
struct cubic_projection {
    exclusion rule=exclusion::none;
    std::size_t products=0;
    std::array<std::vector<int>,3> spins;
    std::optional<amp_expression> zero;
};

// All incoming, omitting polarization suffixes. A missing proof never
// implies a zero. Distinct from angular selection in real open decays.
cubic_projection project_cubic(const model&,const cubic_legs&);
void write_cubic_zero_spinas(const model&,const std::vector<cubic_legs>&,const std::filesystem::path&);
} // namespace sm_loop
} // namespace hepcat
