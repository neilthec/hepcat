#pragma once
#include "reduce.hpp"
namespace hepcat {
// Sum the spin and orbital emissions on a certified minimal Dirac line.
// Both lists are nonempty and contain the external labels of one vector species.
Id mixed_dirac_line(Algebra&, int left, int right, Id mass, Id coupling,
                    const std::vector<int>& positive, const std::vector<int>& negative, bool physical);
}
