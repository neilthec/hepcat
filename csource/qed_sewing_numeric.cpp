#include "qed_sewing.hpp"
#include "reduce.hpp"
#include <algorithm>
#include <numeric>

namespace hepcat {
namespace {
using namespace validation;

// Photon endpoints in the unprojected numerator each occur once. Project
// these two spinors while preserving the momentum and both momentum bases.
void project_photons(const Algebra& a, Id list, const point& p, point& projected) {
    for (Id id : a.node(list).args) {
        const auto& rule = a.node(id);
        const bool angle = rule.head == "OrbitAngle";
        const auto from = a.leg(rule.args[0]) - 1, to = a.leg(rule.args[1]) - 1;
        if (rule.args.size() == 2) {
            (angle ? projected.angles : projected.squares)[from] = (angle ? p.angles : p.squares)[to];
            continue;
        }
        const Id label = a.node(rule.args.at(2)).args.at(0);
        const auto& sub = a.node(label);
        four_vector q{};
        auto accumulate = [&](Id leg) {
            const auto& momentum = p.momenta.at(a.leg(leg)-1);
            for (int j = 0; j < 4; ++j) q[j] += momentum[j];
        };
        if (sub.head == "Multiparticle") for (Id leg : sub.args) accumulate(leg);
        else accumulate(label);
        const complex q01(q[1],-q[2]), q10(q[1],q[2]);
        const real q00 = q[0]+q[3], q11 = q[0]-q[3];
        if (angle) {
            const auto& s = p.squares[to];
            projected.angles[from] = {s[0]*q01-s[1]*q00, s[0]*q11-s[1]*q10};
        } else {
            const auto& s = p.angles[to];
            projected.squares[from] = {s[1]*q00-s[0]*q10, s[1]*q01-s[0]*q11};
        }
    }
}

// Relabel both external spin states and kinematics, including the incoming
// signs carried by the momenta. The photon projections are already fixed.
void remap(const point& from, point& to, const std::vector<int>& map) {
    const auto n = map.size();
    for (std::size_t i = 0; i < n; ++i) {
        const auto j = map[i];
        to.momenta[i] = from.momenta[j];
        to.masses[i] = from.masses[j];
        to.angles[i] = from.angles[j];
        to.squares[i] = from.squares[j];
        to.angle_basis[i] = from.angle_basis[j];
        to.square_basis[i] = from.square_basis[j];
        for (std::size_t k = 0; k < n; ++k)
            to.scalar_products[i*n+k] = from.scalar_products[j*n+map[k]];
    }
}
} // namespace

std::function<validation::complex(const validation::point&)>
qed_sewing_amplitude::evaluator(const validation::parameters& parameters) const {
    const auto nlegs = masses_.size();
    if (!sewings_) return [nlegs](const validation::point& p) -> validation::complex {
        if (p.momenta.size() != nlegs) throw std::invalid_argument("QED phase-space multiplicity mismatch");
        return 0;
    };
    Algebra trial(arena_.get());
    const auto& orbit = arena_->node(root_);
    const Id open = trial.atom("\"Polarization\""), helicity = trial.atom("\"Helicity\"");
    std::unordered_map<Id,Id> memo;
    auto replace = [&](auto& self, Id id) -> Id {
        if (id == open) return helicity;
        if (auto it = memo.find(id); it != memo.end()) return it->second;
        const auto& node = trial.node(id);
        if (!node.compound) return id;
        auto args = node.args;
        for (Id& child : args) child = self(self, child);
        Id out = trial.call(node.head, std::move(args));
        memo.emplace(id, out);
        return out;
    };
    validation::expression_evaluator kernel(trial, replace(replace, orbit.args[4]), parameters);
    validation::expression_evaluator common(trial, orbit.args[3], parameters);
    struct group { std::vector<int> members; bool alternating; };
    std::vector<group> groups;
    for (Id id : trial.node(orbit.args[1]).args) {
        const auto& node = trial.node(id);
        group g{{}, node.head == "OrbitAlternating"};
        for (Id leg : node.args) g.members.push_back(trial.leg(leg)-1);
        groups.push_back(std::move(g));
    }
    return [arena = arena_, rules = orbit.args[2], kernel, common, groups, nlegs](const validation::point& p) {
        if (p.momenta.size() != nlegs || p.masses.size() != nlegs || p.angles.size() != nlegs ||
            p.squares.size() != nlegs || p.angle_basis.size() != nlegs || p.square_basis.size() != nlegs ||
            p.scalar_products.size() != nlegs*nlegs)
            throw std::invalid_argument("Incomplete QED phase-space point or wrong multiplicity");
        auto projected = p, chart = p;
        project_photons(*arena, rules, p, projected);
        std::vector<int> map(nlegs);
        std::iota(map.begin(), map.end(), 0);
        validation::complex sum{}, error{};
        auto visit = [&](auto& self, std::size_t level, int sign) -> void {
            if (level == groups.size()) {
                remap(projected, chart, map);
                const auto corrected = validation::real(sign)*kernel(chart) - error;
                const auto next = sum + corrected;
                error = (next-sum) - corrected;
                sum = next;
                return;
            }
            const auto& g = groups[level];
            auto perm = g.members;
            do {
                int parity = sign;
                for (std::size_t i = 0; i < perm.size(); ++i) {
                    map[g.members[i]] = perm[i];
                    if (g.alternating)
                        for (std::size_t j = 0; j < i; ++j) if (perm[j] > perm[i]) parity = -parity;
                }
                self(self, level+1, parity);
            } while (std::next_permutation(perm.begin(), perm.end()));
        };
        visit(visit, 0, 1);
        return common(p)*sum;
    };
}
} // namespace hepcat
