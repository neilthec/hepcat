#pragma once
#include "reduce.hpp"
#include <optional>

namespace hepcat {
class model;
struct dirac_line_result {
    Id expression;
    std::optional<Id> summand;
    std::vector<int> vector_legs;
};
std::optional<dirac_line_result> certified_dirac_line(
    Algebra&, const model&, const std::vector<std::string>& external, bool physical);
}
