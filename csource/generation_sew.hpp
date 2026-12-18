#pragma once
#include "generation_plan.hpp"
#include "model.hpp"
#include "reduce.hpp"
#include <array>
#include <map>

namespace hepcat::generation {
struct adjoint_frame;
using contact_weights = std::map<std::size_t, std::array<mpq_class,3>>;
// Four massless vector legs, before relabeling to external and internal slots.
Id four_null_pole_form(Algebra&, Id expression, int internal_slot);
// Use the same continuation at the matching point and in attached trees.
Id sew_four_point_current(Algebra&, const model&, const std::vector<std::string>&, const plan&);
// Exchange terms induced by a local four-vector numerator inside a larger tree.
std::vector<Id> vector_contact_basis(Algebra&, const model&, const std::vector<std::string>&, const plan&,
                                     bool replace_references = true, bool physical_references = true,
                                     std::vector<std::size_t>* bridges = nullptr);
// Sum compatible contact insertions and sew their remaining spinor currents.
Id matched_vector_contacts(Algebra&, const model&, const std::vector<std::string>&, const plan&,
                           const contact_weights&);
// Contract a connected tree of minimal adjoint currents before splitting colors.
std::optional<Id> sew_adjoint_tree(Algebra& a, const model& m, const std::vector<std::string>& p,
                                  const plan& row, const std::string& species, const mpq_class& contact,
                                  const adjoint_frame* frame = nullptr, const contact_weights& selected = {});
// A minimal cubic spin-one vertex attached to three certified vector currents.
std::optional<Id> sew_vector_junction(Algebra&, const model&, const std::vector<std::string>&, const plan&);
// The supplied worker arena extends the immutable model expression tree.
Id sew(Algebra& arena, const model&, const std::vector<std::string>& process, const plan&, bool channel,
       bool replace_references = false, bool physical_references = false, bool resolve_emission = false);
Id sew(Algebra& arena, const model&, const std::vector<std::string>& process, const plan&, bool channel,
       bool replace_references, bool physical_references, bool resolve_emission, bool continue_vector_currents);
Id sew(Algebra& arena, const model&, const std::vector<std::string>& process, const plan&, bool channel,
       bool replace_references, bool physical_references, bool resolve_emission, bool continue_vector_currents,
       bool mutual_vectors, const adjoint_frame* frame = nullptr);
} // namespace hepcat::generation
