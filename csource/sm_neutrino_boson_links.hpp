#pragma once
#include "sm_symbolic_inputs.hpp"
#include <array>

namespace hepcat::sm_loop::ew_detail {
// Incoming two-by-two dyads with their adjugates implicit. All polarization
// entries can be off-shell currents. Keep the three squared chords exact.
struct triplet_leg {
    std::string field;
    std::array<Id,4> momentum,polarization;
    Id square;
};
struct tree_branch {
    std::string field;
    std::array<Id,4> polarization;
    Id strength,relative;
};
std::vector<tree_branch> tree_branches(const model&,Algebra&,const std::array<triplet_leg,2>&);
// With the opposite end projected along a conserved spin product.
// The first returns the coefficient of the stripped three-gluon current,
// the second the relative two-point correction on the exchanged line.
Id gluon_triplet(const model&,Algebra&,const std::array<triplet_leg,3>&);
Id gluon_transverse(const model&,Algebra&,Id square);
Id proper_triplet(const model&,Algebra&,const std::array<triplet_leg,3>&);
}

namespace hepcat::sm_loop::neutrino_detail {
inline std::string polarizations(char p) {
    if (p=='A') return "xy";
    if (p=='Z') return "xyL";
    if (p=='h') return "h";
    throw std::invalid_argument("Expected A, Z or h");
}
inline void check(const model& sm,const std::string& pair,const std::string& field) {
    if (pair.size()!=2 || pair[0]>pair[1])
        throw std::invalid_argument("Order the bosons as A, Z, h");
    for (char b:pair) polarizations(b);
    const auto& f=sm.particle(field);
    if (f.name!=field || f.spin2!=1 || f.color!=1 || f.mass!="0")
        throw std::invalid_argument("Expected a massless neutrino");
}
}
