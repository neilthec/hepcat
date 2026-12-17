#pragma once
#include "reduce.hpp"

namespace hepcat {
// Bounded distribution for cross-channel cancellations.
std::optional<Id> expand_current_products(Algebra&, Id);
// Optional external-kinematics pass. Input and result belong to the caller's
// scratch arena. Does not require a model, a tree or a list of channels.
Id contract_conserved_currents(Algebra&, Id);
}
