#pragma once
#include "sm_neutral_pair.hpp"

namespace hepcat::sm_loop::pair_detail {

// By default a public neutral-current answer must exhaust the possible
// fermion pairings. Only the exchange assembler may request just the
// annihilation component of a process with two pairings.
struct pairing {
    const model& sm;
    const std::string& beam;
    const std::string& field;
    std::array<int,4> helicity;
    bool isolate=false;
    bool exchange_rows=false;
    // Elastic currents with two incoming neutrinos, and the second
    // assignment of the two outgoing spinors for identical fermions.
    bool reverse_second=false;
    bool swap_daughters=false;
    // Unlike an exchange contribution to annihilation, these
    // orderings have two physical elastic beams from the start.
    enum class incident { pair, particle, antiparticle };
    incident beam_order=incident::pair;

    pair_virtual_expression photons() const;

    weak_vertex_expression fermion_vertices() const;
    boson_vertex_expression boson_vertices() const;
    weak_product_expression boxes() const;
    closed_pair_expression closed() const;
    weak_pair_expression weak() const;
    neutral_pair_expression neutral() const;
};
} // namespace hepcat::sm_loop::pair_detail
