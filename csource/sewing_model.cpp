#include "sewing_model.hpp"

#include <algorithm>
#include <set>
#include <stdexcept>

namespace hepcat {
namespace {
using legs = std::vector<std::string>;

legs signature(legs names) {
    std::sort(names.begin(), names.end());
    return names;
}

std::string label(const legs& names) {
    std::string text;
    for (const auto& p : names) text += (text.empty() ? "" : ",") + p;
    return text;
}

// A pair of three-vector interactions has a local spinor pairing left
// undetermined by the cubic residues. Require an independent measurement
// for each such four-vector combination. For two helicities of a massless
// species the mixed pair resolves the contact. An adjoint self-interaction
// has one coefficient fixed by the two-plus, two-minus component.
std::set<legs> required_contacts(const model& cubic) {
    std::set<legs> needed;
    std::map<std::string, std::set<legs>> pairs;
    for (const auto& row : cubic.vertices()) {
        if (!std::all_of(row.legs.begin(),row.legs.end(),
                [&](const auto& leg) { return cubic.particle(leg).spin2 == 2; })) continue;
        const auto& first = cubic.particle(row.legs.front());
        if (first.mass == "0" && first.color == 8 &&
            std::all_of(row.legs.begin(),row.legs.end(),
                [&](const auto& leg) { return cubic.particle(leg).name == first.name; })) {
            needed.insert(signature({first.name,first.name,first.antiname,first.antiname}));
            continue;
        }
        for (std::size_t k=0; k<3; ++k) {
            const auto& line = row.legs[k];
            if (cubic.particle(line).color != 1)
                throw std::invalid_argument("Unsupported vector color structure for " + label(row.legs));
            pairs[line].insert(signature({row.legs[(k+1)%3],row.legs[(k+2)%3]}));
        }
    }
    for (const auto& [carrier, left] : pairs) {
        const auto right = pairs.find(cubic.antiparticle(carrier));
        if (right == pairs.end()) continue;
        for (const auto& a : left)
            for (const auto& b : right->second) {
                const auto external = signature({a[0],a[1],b[0],b[1]});
                legs light;
                for (const auto& leg : external)
                    if (cubic.particle(leg).mass == "0") light.push_back(leg);
                if (light.size() == 2 && light[0] == light[1] &&
                    cubic.antiparticle(light[0]) != light[0]) continue;
                needed.insert(external);
            }
    }
    return needed;
}

} // namespace

sewing_model make_sewing_model(const model& elementary, const model& complete_four) {
    const auto cubics = elementary.cubic_inputs(complete_four);
    for (const auto& p : cubics.particles()) {
        const auto& q = complete_four.particle(p.name);
        if (q.name != p.name || q.antiname != p.antiname || q.spin2 != p.spin2 ||
            q.color != p.color || q.mass != p.mass)
            throw std::invalid_argument("Incompatible sewing species " + p.name);
    }
    auto required = required_contacts(cubics);
    // An independent elementary table can declare additional interactions,
    // for example four scalars. When the same complete catalog supplies
    // both multiplicities, its exchange amplitudes are not local vertices.
    const bool same = elementary.same_catalog(complete_four);
    if (!same)
        for (const auto& row : elementary.vertices()) {
            if (row.legs.size() == 4) required.insert(signature(row.legs));
            if (row.legs.size() > 4)
                throw std::invalid_argument("Cannot reduce higher elementary interactions to cubic sewing inputs");
        }

    std::vector<legs> selected;
    auto matched = generation::match_vector_blocks(cubics, complete_four, &selected);
    if (!matched) throw std::invalid_argument("Ambiguous or incompatible four-point sewing inputs");
    for (const auto& row : selected) required.erase(signature(row));
    if (!required.empty())
        throw std::invalid_argument("Missing, unfinished or unsupported four-point sewing input for " +
                                    label(*required.begin()));
    if (complete_four.is_sewing_four_point() && selected.size() != complete_four.vertices().size())
        throw std::invalid_argument("Could not reproduce every four-point sewing input");
    return {std::move(*matched), std::move(selected), complete_four, same ? cubics : elementary};
}

} // namespace hepcat
