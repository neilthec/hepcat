#pragma once

#include "generation_current.hpp"
#include "sewing_blocks.hpp"
#include <algorithm>
#include <array>

namespace hepcat::generation {

// Parke-Taylor (Phys. Rev. Lett. 56, 2459) in the half-ladder color basis
// of Del Duca, Dixon and Maltoni (hep-ph/9910563).
// The minority-helicity legs are the fixed ends of each color chain. This
// cancels the closing bracket before generating any term of the sum.
inline std::optional<amp_expression> sew_adjoint_mhv(const matched_vertices& blocks,
                                                    const std::vector<std::string>& legs) {
    const model& m = blocks.vertices;
    if (legs.size() < 4 || m.is_feynman() || blocks.adjoint_contacts.empty()) return {};
    const auto& gauge = m.particle(legs.front());
    if (gauge.mass != "0" || gauge.spin2 != 2 || gauge.color != 8) return {};
    const auto matched = blocks.adjoint_contacts.find(gauge.name);
    // In gauge_tree each cubic contributes -1/2 times its normalization.
    // In that basis the minimal gauge-theory contact has coefficient -2.
    // A different four-point match must stay on the ordinary sewing path.
    if (matched == blocks.adjoint_contacts.end() || matched->second != -2) return {};
    std::vector<int> plus, minus;
    for (std::size_t i = 0; i < legs.size(); ++i) {
        if (legs[i] == gauge.name) plus.push_back(i + 1);
        else if (legs[i] == gauge.antiname) minus.push_back(i + 1);
        else return {};
    }
    if (std::min(plus.size(), minus.size()) > 2) return {};

    Algebra a(&m.algebra());
    std::array<std::optional<Id>, 2> coupling;
    for (std::size_t k = 0; k < m.vertices().size(); ++k) {
        const auto& v = m.vertices()[k];
        // A tree with only this species on the outside could depend on
        // other particles only if a vertex has just one foreign leg.
        const auto foreign = std::count_if(v.legs.begin(), v.legs.end(),
            [&](const auto& s) { return m.particle(s).name != gauge.name; });
        if (foreign >= 2) continue;
        if (foreign || v.pending_constructive_derivation || v.legs.size() != 3) return {};
        const auto cubic = minimal_vector_cubic(m, vertex{k, {1, 2, 3}});
        if (!cubic || coupling[cubic->angle]) return {};
        const auto repeated = cubic->angle ? gauge.antiname : gauge.name;
        const int i = cubic->first_slot, j = cubic->second_slot;
        if (v.legs[i] != repeated || v.legs[j] != repeated || v.legs[3-i-j] == repeated) return {};
        // Bring the bracket monomial and the antisymmetric color tensor
        // into the same cyclic orientation as the ladder.
        const int orientation = (i+1)%3 == j ? 1 : -1;
        coupling[cubic->angle] = a.mul({a.exact(orientation * cubic->normalization), v.factor});
    }
    if (!coupling[0] || coupling[0] != coupling[1]) return {};

    // Only after certifying the minimal gauge sector can we choose one
    // common reference for the like helicities. With one opposite helicity
    // use that leg as their reference. All polarization dyads are then
    // mutually orthogonal, including at four points where the explicit
    // contact calibration uses a cyclic reference instead.
    if (std::min(plus.size(), minus.size()) < 2)
        return amp_expression(a, a.integer(0), std::vector<std::string>(legs.size(), "0"));

    const bool angle = minus.size() == 2;
    const auto& ends = angle ? minus : plus;
    auto& middle = angle ? plus : minus;
    const auto hand = a.atom(angle ? "\"Angle\"" : "\"Square\"");
    auto spinor = [&](int i) {
        return a.call("Spinor", {a.atom("\"Helicity\""), hand, a.integer(i)});
    };
    auto bracket = [&](int i, int j) { return a.call("SpinorChain", {spinor(i), spinor(j)}); };
    auto external = [&](int i) { return a.call("ConstructiveDiagrams`ColorIndex", {a.integer(i)}); };
    const Id coefficient = a.mul({a.integer(-1), a.pow(bracket(ends.front(), ends.back()), 3),
                                  a.pow(a.mul({a.atom("System`I"), *coupling[0]}), middle.size())});
    std::vector<Id> summands;
    do {
        Id left = external(ends.front());
        int prev = ends.front();
        std::vector<Id> factors;
        std::vector<int> cut{prev};
        for (const int leg : middle) {
            factors.push_back(a.pow(bracket(prev, leg), -1));
            prev = leg;
            cut.insert(std::lower_bound(cut.begin(), cut.end(), leg), leg);
            Id right = external(ends.back());
            if (cut.size()+1 < legs.size()) {
                std::vector<Id> list;
                for (int i : cut) list.push_back(a.integer(i));
                right = a.call("ConstructiveDiagrams`Private`colorInternalIndex",
                               {a.call("List", list), a.integer(8)});
            }
            factors.push_back(a.call("ConstructiveDiagrams`ColorStructure", {left, external(leg), right}));
            left = right;
        }
        factors.push_back(a.pow(bracket(prev, ends.back()), -1));
        summands.push_back(a.mul(std::move(factors)));
    } while (std::next_permutation(middle.begin(), middle.end()));
    return amp_expression(a, a.mul({coefficient, a.add(std::move(summands))}),
                          std::vector<std::string>(legs.size(), "0"));
}
} // namespace hepcat::generation
