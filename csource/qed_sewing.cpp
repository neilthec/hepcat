#include "qed_sewing.hpp"
#include "generation_plan.hpp"
#include "generation_sew.hpp"
#include "model_orbit.hpp"

#include <algorithm>
#include <limits>
#include <map>
#include <stdexcept>

namespace hepcat {
namespace {
using mask = std::uint64_t;
using cuts = std::vector<mask>;

mask canonical_cut(mask side, mask all) {
    const mask other = all ^ side;
    auto order = [](mask x) { return std::make_pair(__builtin_popcountll(x), x); };
    return order(side) < order(other) ? side : other;
}

cuts cut_key(const generation::term& term, mask all) {
    cuts key;
    for (const auto& edge : term.edges) {
        mask side = 0;
        for (int leg : edge.legs) side |= mask(1) << (leg - 1);
        key.push_back(canonical_cut(side, all));
    }
    std::sort(key.begin(), key.end());
    return key;
}

cuts transpose(cuts key, int i, int j, mask all) {
    const mask both = (mask(1) << i) | (mask(1) << j);
    for (mask& side : key) {
        if ((side & both) != 0 && (side & both) != both)
            side = canonical_cut(side ^ both, all);
    }
    std::sort(key.begin(), key.end());
    return key;
}

// Copy only the reachable expression, preserving common subexpressions.
Id copy_seed(const Algebra& source, Id root, Algebra& result) {
    std::unordered_map<Id, Id> copied;
    auto visit = [&](auto& self, Id id) -> Id {
        if (auto it = copied.find(id); it != copied.end()) return it->second;
        const auto& n = source.node(id);
        auto args = n.args;
        for (Id& child : args) child = self(self, child);
        Id out = result.raw(n.head, std::move(args), n.compound);
        copied.emplace(id, out);
        return out;
    };
    return visit(visit, root);
}

Id projected_orbit(Algebra& a, Id kernel, const std::vector<std::string>& particles,
                   const std::vector<std::vector<int>>& groups, bool physical, Id mass) {
    std::vector<Id> symmetry, projection, denominators;
    for (std::size_t g = 0; g < groups.size(); ++g) {
        if (groups[g].size() < 2) continue;
        std::vector<Id> labels;
        for (int i : groups[g]) labels.push_back(a.integer(i + 1));
        symmetry.push_back(a.call(g == 2 ? "OrbitSymmetric" : "OrbitAlternating", labels));
    }
    const auto& photons = groups[2];
    auto helicity = [&](bool angle, Id leg) {
        return a.call("Spinor", {a.atom("\"Helicity\""), a.atom(angle ? "\"Angle\"" : "\"Square\""), leg});
    };
    std::vector<int> charged = groups[0];
    charged.insert(charged.end(), groups[1].begin(), groups[1].end());
    std::sort(charged.begin(), charged.end());
    for (std::size_t j = 0; j < photons.size(); ++j) {
        const bool angle = particles[photons[j]] == "A.+";
        const Id leg = a.integer(photons[j] + 1);
        std::vector<Id> rule{leg};
        Id denominator;
        if (physical || photons.size() == 1) {
            std::vector<Id> spectator, poles;
            for (int k = 0; k < (physical ? 1 : 2); ++k) {
                const Id other = a.integer(charged[k] + 1);
                spectator.push_back(other);
                Id momentum = a.call("Mom", {a.call("Multiparticle", {other, leg})});
                poles.push_back(a.call("PropDen", {momentum, mass}));
            }
            rule.push_back(leg);
            rule.push_back(a.call("Mom", {physical ? spectator[0] : a.call("Multiparticle", spectator)}));
            denominator = a.add(std::move(poles));
        } else {
            Id reference = a.integer(photons[(j + 1) % photons.size()] + 1);
            rule.push_back(reference);
            denominator = a.call("SpinorChain", {helicity(angle, reference), helicity(angle, leg)});
        }
        projection.push_back(a.call(angle ? "OrbitAngle" : "OrbitSquare", rule));
        denominators.push_back(a.pow(denominator, -1));
    }
    return a.call("ModelLegOrbit", {a.integer(particles.size()), a.call("List", symmetry),
        a.call("List", projection), a.mul(std::move(denominators)), kernel});
}
} // namespace

qed_sewing_amplitude::qed_sewing_amplitude(std::shared_ptr<const Algebra> arena, Id root,
        std::vector<std::string> masses, std::size_t orbits, std::size_t sewings)
    : arena_(std::move(arena)), root_(root), masses_(std::move(masses)), orbits_(orbits), sewings_(sewings) {}

amp_expression qed_sewing_amplitude::expanded() const {
    Algebra a(arena_.get());
    const auto expanded = model_detail::expand_leg_orbit(a, root_);
    return amp_expression(a, expanded, masses_);
}

std::string qed_sewing_amplitude::compact_expression() const { return arena_->format(root_); }

qed_sewing_amplitude generate_qed_amitude(const std::vector<std::string>& particles,
                                          const model& blocks, generation_references preference) {
    if (particles.size() < 4 || particles.size() > std::numeric_limits<mask>::digits)
        throw std::invalid_argument("QED charged sewing requires four through 64 external legs");
    if (preference != generation_references::physical && preference != generation_references::cyclic &&
        preference != generation_references::automatic)
        throw std::invalid_argument("Choose physical or cyclic external photon references for QED sewing");
    if (blocks.is_feynman() || blocks.vertices().size() != 2 ||
        blocks.particle("e").spin2 != 1 || blocks.particle("e").mass == "0" ||
        blocks.antiparticle("e") != "E" || blocks.particle("A.+").spin2 != 2 ||
        blocks.particle("A.+").mass != "0" || blocks.antiparticle("A.+") != "A.-")
        throw std::invalid_argument("Supply the two on-shell QED sewing blocks");
    bool emission = false, four_fermion = false;
    for (const auto& row : blocks.vertices()) {
        if (row.pending_constructive_derivation) throw std::invalid_argument("Unresolved QED sewing block");
        if (row.legs == std::vector<std::string>{"e", "E", "A.+"}) {
            const auto text = blocks.algebra().format(row.expression);
            emission = text.find("Spinor[\"Polarization\",\"Angle\",3]") != std::string::npos &&
                       text.find("Spinor[\"Polarization\",\"Square\",3]") != std::string::npos;
        }
        if (row.legs == std::vector<std::string>{"e", "E", "E", "e"}) four_fermion = true;
    }
    if (!emission || !four_fermion) throw std::invalid_argument("Missing four-fermion or open emission block");

    std::vector<std::vector<int>> groups(3);
    std::vector<std::string> masses, unpolarized = particles;
    for (std::size_t i = 0; i < particles.size(); ++i) {
        const auto& leg = particles[i];
        if (leg != "e" && leg != "E" && leg != "A.+" && leg != "A.-")
            throw std::invalid_argument("Unknown single-flavor QED leg: " + leg);
        int group = leg == "e" ? 0 : leg == "E" ? 1 : 2;
        groups[group].push_back(static_cast<int>(i));
        masses.push_back(blocks.particle(leg).mass);
        if (group == 2) unpolarized[i] = "A.+";
    }
    auto arena = std::make_shared<Algebra>();
    if (groups[0].empty() || groups[0].size() != groups[1].size())
        return {arena, arena->integer(0), std::move(masses), 0, 0};

    const mask all = ~mask(0) >> (std::numeric_limits<mask>::digits - particles.size());
    auto plans = generation::charged_block_plans(blocks, unpolarized);
    std::map<cuts, std::size_t> keys;
    std::vector<bool> visited(plans.size());
    for (std::size_t i = 0; i < plans.size(); ++i) {
        if (plans[i].terms.size() != 1 || !keys.emplace(cut_key(plans[i].terms[0], all), i).second)
            throw std::logic_error("Ambiguous charged-block sewing");
    }
    if (keys.empty()) throw std::logic_error("No connected charged-block sewings");
    mpz_class group_order = 1;
    for (const auto& group : groups)
        for (std::size_t k = 2; k <= group.size(); ++k) group_order *= k;

    std::vector<Id> pieces;
    for (const auto& [key,index] : keys) {
        if (visited[index]) continue;
        std::vector<const cuts*> orbit{&key};
        visited[index] = true;
        // Adjacent transpositions generate each species' full permutation group.
        // Walk distinct charged-cut images to determine the stabilizer exactly.
        for (std::size_t pos = 0; pos < orbit.size(); ++pos)
            for (const auto& group : groups)
                for (std::size_t j = 1; j < group.size(); ++j) {
                    auto image = keys.find(transpose(*orbit[pos], group[j-1], group[j], all));
                    if (image == keys.end()) throw std::logic_error("Missing identical-particle image");
                    if (!visited[image->second]) {
                        visited[image->second] = true;
                        orbit.push_back(&image->first);
                    }
                }
        if (group_order % orbit.size() != 0) throw std::logic_error("Nonintegral orbit stabilizer");
        mpq_class weight(orbit.size(), group_order);
        weight.canonicalize();
        Algebra trial(&blocks.algebra());
        Id seed = generation::sew(trial, blocks, unpolarized, plans[index], false, false, false);
        // Detach the small representative from the model and its temporary nodes.
        Id owned = copy_seed(trial, seed, *arena);
        pieces.push_back(arena->mul({arena->exact(weight), owned}));
    }
    const auto norbits = pieces.size();
    Id kernel = arena->add(std::move(pieces));
    Id root = projected_orbit(*arena, kernel, particles, groups, preference != generation_references::cyclic,
                              arena->parse(blocks.particle("e").mass));
    return {std::move(arena), root, std::move(masses), norbits, plans.size()};
}
} // namespace hepcat
