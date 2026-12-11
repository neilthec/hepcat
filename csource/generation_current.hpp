#pragma once
#include "generation_plan.hpp"
#include "model.hpp"
#include "reduce.hpp"

namespace hepcat::generation {
struct vector_cubic {
    int first_slot, second_slot; // positions of the repeated helicity, zero based
    bool angle;
    mpq_class normalization;
};
std::optional<vector_cubic> minimal_vector_cubic(const model&, const vertex&);
std::optional<vector_cubic> minimal_vector_corner(const model&, const vertex&, const std::vector<int>& null_pair);
// Scalar multiplying the minimal cyclic massive three-vector current, when
// all six signed angle/square triangles in the model have its mass weights.
std::optional<Id> massive_vector_cubic_factor(Algebra&, const model&, const model_vertex&);
void resolve_diagram_colors(std::vector<plan>&, const model&, const std::vector<std::string>&);
Id vertex_color(Algebra&, const model&, const term&, std::size_t vertex_index,
                const std::vector<std::string>& process);
Id relabel_color(Algebra&, const model&, const term&, std::size_t vertex_index, Id tensor,
                 const std::vector<std::string>& process);
} // namespace hepcat::generation
