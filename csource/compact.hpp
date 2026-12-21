#pragma once

#include "reduce.hpp"

namespace hepcat::compact_detail {
enum class output { plain, tex, wolfram };

std::string format(const Algebra&, Id, output);
std::vector<std::string> render(const Algebra&, const std::vector<Id>& rows, bool tex);

} // namespace hepcat::compact_detail
