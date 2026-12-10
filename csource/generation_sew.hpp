#pragma once
#include "generation_plan.hpp"
#include "model.hpp"
#include "reduce.hpp"

namespace hepcat::generation {
// A minimal cubic spin-one vertex attached to three certified vector currents.
std::optional<Id> sew_vector_junction(Algebra&, const model&, const std::vector<std::string>&, const plan&);
// The supplied worker arena extends the immutable model expression tree.
Id sew(Algebra& arena, const model&, const std::vector<std::string>& process, const plan&, bool channel,
       bool replace_references = false, bool physical_references = false, bool resolve_emission = false);
Id sew(Algebra& arena, const model&, const std::vector<std::string>& process, const plan&, bool channel,
       bool replace_references, bool physical_references, bool resolve_emission, bool continue_vector_currents);
Id sew(Algebra& arena, const model&, const std::vector<std::string>& process, const plan&, bool channel,
       bool replace_references, bool physical_references, bool resolve_emission, bool continue_vector_currents,
       bool mutual_vectors);
} // namespace hepcat::generation
