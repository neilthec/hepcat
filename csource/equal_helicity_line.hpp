#pragma once
#include "reduce.hpp"
#include <optional>

namespace hepcat {
class model;
struct equal_helicity_result {
    Id expression, summand;
    std::vector<int> vector_legs;
};
std::optional<equal_helicity_result> equal_helicity_dirac_line(
    Algebra&, const model&, const std::vector<std::string>& external, bool physical);
}
