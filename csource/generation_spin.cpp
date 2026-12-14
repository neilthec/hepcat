#include "generation_spin.hpp"
#include <algorithm>
#include <cmath>
#include <functional>
#include <limits>
#include <numeric>
#include <stdexcept>

namespace hepcat::generation {
namespace {
using word = std::vector<Id>;
struct spin_sum {
    Algebra& a;
    Id momentum, mass;
    int spin;
    Id upper, lower, angle;
    std::unordered_map<Id, bool> dependent;
    bool endpoint(Id id) const {
        const Node& n = a.node(id);
        return n.head == "Spinor" && n.args.size() == 5 && n.args[3] == momentum &&
               (n.args[1] == upper || n.args[1] == lower);
    }
    bool depends(Id id) {
        if (auto it = dependent.find(id); it != dependent.end()) return it->second;
        const auto& n = a.node(id);
        bool answer =
            endpoint(id) || std::any_of(n.args.begin(), n.args.end(), [&](Id x) { return depends(x); });
        return dependent.emplace(id, answer).first->second;
    }
    // Distribute only products containing the internal spin variable. Scalar
    // prefactors, other spin variables and propagator denominators stay intact.
    using terms = std::vector<word>;
    static terms multiply(const terms& x, const terms& y) {
        terms out;
        if (!x.empty() && y.size() > out.max_size() / x.size())
            throw std::length_error("spin polynomial too large");
        out.reserve(x.size() * y.size());
        for (const auto& left : x)
            for (const auto& right : y) {
                auto& row = out.emplace_back(left);
                row.insert(row.end(), right.begin(), right.end());
            }
        return out;
    }
    terms expand(Id id) {
        if (!depends(id)) return {{id}};
        const auto& n = a.node(id);
        if (n.head == "SpinorChain") return {{id}};
        if (n.head == "Plus") {
            terms out;
            for (Id child : n.args) {
                auto part = expand(child);
                out.insert(out.end(), std::make_move_iterator(part.begin()),
                           std::make_move_iterator(part.end()));
            }
            return out;
        }
        if (n.head == "Times") {
            terms out(1);
            for (Id child : n.args)
                out = multiply(out, expand(child));
            return out;
        }
        if (n.head == "Power" && n.args.size() == 2) {
            mpq_class q;
            if (a.number(n.args[1], q) && q.get_den() == 1 && q >= 0 && q <= 2 * spin) {
                auto factor = expand(n.args[0]);
                terms out(1);
                for (long j = 0; j < q.get_num().get_si(); ++j)
                    out = multiply(out, factor);
                return out;
            }
        }
        throw std::invalid_argument("an internal massive spin must enter polynomially in spinor chains: " +
                                    n.head);
    }
    struct port {
        size_t chain;
        bool left;
    };
    Id contract(std::vector<word> chains, word factors, const std::vector<int>& order) {
        int ui = 0, li = 0;
        for (auto& chain : chains)
            for (auto pos : {size_t(0), chain.size() - 1}) {
                auto id = chain[pos];
                if (!endpoint(id)) continue;
                auto args = a.node(id).args;
                int index = args[1] == upper ? ui++ : order.at(li++);
                args.back() = a.integer(index + 1);
                chain[pos] = a.call("Spinor", std::move(args));
            }
        if (ui != spin || li != spin)
            throw std::invalid_argument("internal spinor count disagrees with the model's twice-spin");
        int sign = 1;
        for (int ix = 1; ix <= spin; ++ix) {
            port up{}, down{};
            for (size_t c = 0; c < chains.size(); ++c) {
                auto& z = chains[c];
                if (z.empty()) continue;
                for (bool left : {true, false}) {
                    Id id = left ? z.front() : z.back();
                    if (endpoint(id) && a.leg(a.node(id).args[4]) == ix)
                        (a.node(id).args[1] == upper ? up : down) = {c, left};
                }
            }
            auto& x = chains[up.chain];
            auto& y = chains[down.chain];
            const bool au = a.node(up.left ? x.front() : x.back()).args[2] == angle;
            const bool ad = a.node(down.left ? y.front() : y.back()).args[2] == angle;
            if (up.chain == down.chain) {
                // Closing the upper ket onto the lower bra completes a chiral trace.
                if (up.left ? !ad : !au) sign = -sign;
                if (up.left) sign = -sign;
                word body(x.begin() + 1, x.end() - 1);
                if (au == ad) {
                    factors.push_back(mass);
                    if (!au && body.size() > 1) std::rotate(body.begin(), body.begin() + 1, body.end());
                } else if (a.node(x.front()).args[2] == angle)
                    body.push_back(a.call("Mom", {momentum}));
                else
                    body.insert(body.begin(), a.call("Mom", {momentum}));
                factors.push_back(a.call("SpinorTrace", std::move(body)));
                x.clear();
            } else {
                if (up.left) {
                    if (x.size() % 2 == 0) sign = -sign;
                    std::reverse(x.begin(), x.end());
                }
                if (!down.left) {
                    if (y.size() % 2 == 0) sign = -sign;
                    std::reverse(y.begin(), y.end());
                }
                if (!au) sign = -sign;
                x.pop_back();
                if (au == ad)
                    factors.push_back(mass);
                else
                    x.push_back(a.call("Mom", {momentum}));
                x.insert(x.end(), y.begin() + 1, y.end());
                y.clear();
            }
        }
        for (auto& chain : chains)
            if (!chain.empty()) factors.push_back(a.call("SpinorChain", std::move(chain)));
        factors.push_back(a.integer(sign));
        return a.mul(std::move(factors));
    }
    // The contraction is a linear map on a polynomial with one open spinor.
    // Push a single chain through its partner's sum, retaining shared sums and
    // scalar factors. Higher spin and spin traces use the full contraction.
    std::optional<Id> contract_linear_product(Id expr) {
        if (spin != 1 || a.node(expr).head != "Times") return {};
        word active, scalar;
        for (Id f : a.node(expr).args)
            (depends(f) ? active : scalar).push_back(f);
        if (active.size() != 2) return {};
        if (a.node(active[0]).head != "SpinorChain") std::swap(active[0], active[1]);
        const auto& fixed = a.node(active[0]);
        if (fixed.head != "SpinorChain" || fixed.args.size() < 2 ||
            endpoint(fixed.args.front()) == endpoint(fixed.args.back()) ||
            a.node(active[1]).head != "Plus") return {};

        const Id fixed_port = endpoint(fixed.args.front()) ? fixed.args.front() : fixed.args.back();
        std::unordered_map<Id, Id> memo;
        auto apply = [&](auto& self, Id id) -> std::optional<Id> {
            if (auto it = memo.find(id); it != memo.end()) return it->second;
            const auto& n = a.node(id);
            Id result;
            if (n.head == "SpinorChain" && n.args.size() >= 2 &&
                endpoint(n.args.front()) != endpoint(n.args.back())) {
                const Id port = endpoint(n.args.front()) ? n.args.front() : n.args.back();
                if (a.node(port).args[1] == a.node(fixed_port).args[1]) return {};
                result = contract({fixed.args, n.args}, {}, {0});
            } else if (n.head == "Plus") {
                word summands;
                summands.reserve(n.args.size());
                for (Id term : n.args) {
                    auto image = self(self, term);
                    if (!image) return {};
                    summands.push_back(*image);
                }
                result = a.add(std::move(summands));
            } else if (n.head == "Times") {
                word factors = n.args;
                auto term = std::find_if(factors.begin(), factors.end(), [&](Id f) { return depends(f); });
                if (term == factors.end() ||
                    std::any_of(term + 1, factors.end(), [&](Id f) { return depends(f); })) return {};
                auto image = self(self, *term);
                if (!image) return {};
                *term = *image;
                result = a.mul(std::move(factors));
            } else return {};
            memo.emplace(id, result);
            return result;
        };
        auto contracted = apply(apply, active[1]);
        if (!contracted) return {};
        scalar.push_back(*contracted);
        return a.mul(std::move(scalar));
    }
    // The symmetric spin-one sum of two mixed currents has a metric term
    // and one product of longitudinal contractions. Contract the angle and
    // square ends on EACH side into P to form the latter. This form avoids
    // introducing det(P) and then having to replace it by M^2 off the pole.
    std::optional<Id> vector_projector(const std::vector<word>& chains) {
        auto longitudinal = chains;
        int original_index[2][2] = {{-1,-1},{-1,-1}};
        int longitudinal_index[2][2] = {};
        int next_on_side[2] = {}, next_of_chirality[2] = {};
        for (auto& chain : longitudinal) {
            for (auto end : {std::size_t(0), chain.size() - 1}) {
                if (!endpoint(chain[end])) continue;
                auto args = a.node(chain[end]).args;
                const int side = args[1] == upper ? 0 : 1;
                const int chirality = args[2] == angle ? 0 : 1;
                if (original_index[side][chirality] >= 0) return {};
                original_index[side][chirality] = next_on_side[side]++;
                longitudinal_index[side][chirality] = next_of_chirality[chirality]++;
                // Pair the two ends on each side of the cut with each other.
                args[1] = chirality == 0 ? upper : lower;
                chain[end] = a.call("Spinor", std::move(args));
            }
        }
        if (next_on_side[0] != 2 || next_on_side[1] != 2) return {};
        std::vector<int> metric_order(2), longitudinal_order(2);
        for (int chirality : {0,1})
            metric_order[original_index[1][chirality]] = original_index[0][chirality];
        for (int side : {0,1})
            longitudinal_order[longitudinal_index[side][1]] = longitudinal_index[side][0];
        const Id metric = contract(chains, {}, metric_order);
        const Id parallel = contract(std::move(longitudinal), {}, longitudinal_order);
        return a.add({metric, a.mul({a.exact(mpq_class(-1, 2)), parallel})});
    }
    Id apply(Id expr) {
        if (expr == a.integer(0)) return expr;
        if (spin < 1 || spin > 4)
            throw std::invalid_argument("constructive massive sewing supports twice-spin one through four");
        if (auto result = contract_linear_product(expr)) return *result;
        return a.add(project_terms(expr, {}));
    }
    word project_terms(Id expr, std::optional<Id> inverse_propagator,
                       vector_projection_cache* cache = nullptr) {
        std::vector<int> perm(spin);
        std::iota(perm.begin(), perm.end(), 0);
        word result;
        for (auto& monomial : expand(expr)) {
            std::vector<word> chains;
            word factors, open;
            int up = 0, lo = 0;
            for (auto id : monomial) {
                const auto& n = a.node(id);
                if (n.head == "SpinorChain" && depends(id)) {
                    if (n.args.size() < 2) throw std::invalid_argument("invalid spinor chain in model");
                    if (cache)
                        open.push_back(id);
                    else
                        chains.push_back(n.args);
                    for (Id e : {n.args.front(), n.args.back()})
                        if (endpoint(e)) (a.node(e).args[1] == upper ? up : lo)++;
                } else
                    factors.push_back(id);
            }
            if (up != spin || lo != spin)
                throw std::invalid_argument("internal massive spinor count " + std::to_string(up) + "/" +
                                            std::to_string(lo) + " disagrees with model twice-spin " +
                                            std::to_string(spin));
            if (cache) {
                // The chain IDs include both orientations, all insertions,
                // and the endpoints of other, still open spin sums. Signs,
                // color and spectator factors stay with this monomial.
                if (auto it = cache->values.find(open); it != cache->values.end()) {
                    ++cache->hits;
                    factors.push_back(it->second);
                    result.push_back(a.mul(std::move(factors)));
                    continue;
                }
                for (Id id : open)
                    chains.push_back(a.node(id).args);
            }
            if (inverse_propagator && *inverse_propagator != a.integer(0)) {
                if (auto projected = vector_projector(chains)) {
                    // Bound the index independently of the number of trees.
                    if (cache && cache->values.size() < 4096)
                        cache->values.emplace(std::move(open), *projected);
                    factors.push_back(*projected);
                    result.push_back(a.mul(std::move(factors)));
                    continue;
                }
            }
            word pieces;
            do {
                pieces.push_back(contract(chains, {}, perm));
            } while (std::next_permutation(perm.begin(), perm.end()));
            mpq_class normalization(1, static_cast<unsigned long>(pieces.size()));
            factors.push_back(a.exact(normalization));
            factors.push_back(a.add(std::move(pieces)));
            result.push_back(a.mul(std::move(factors)));
        }
        return result;
    }
};
} // namespace
double open_spin_terms(const Algebra& a, Id root, int slot) {
    // A sum independent of this spin remains a single factor. Count only
    // branches that the spin sum may distribute. Saturation affects ranking
    // alone and never drops an algebraic term.
    const double limit = static_cast<double>(std::numeric_limits<std::size_t>::max());
    std::unordered_map<Id,double> memo;
    auto count = [&](auto& self, Id id) -> double {
        if (auto it = memo.find(id); it != memo.end()) return it->second;
        const auto& n = a.node(id);
        double width = 0;
        if (n.head == "Spinor" && n.args.size() >= 3) {
            const auto label = n.args[n.args.size() == 5 ? 3 : 2];
            width = a.leg(label) == slot ? 1 : 0;
        } else if (n.head == "Plus" || n.head == "Times") {
            bool active = false;
            const bool sum = n.head == "Plus";
            double terms = sum ? 0 : 1;
            for (Id child : n.args) {
                const double part = self(self,child);
                active |= part > 0;
                terms = std::min(limit, sum ? terms + std::max(1.0,part) : terms * std::max(1.0,part));
            }
            if (active) width = terms;
        } else if (n.head == "Power" && n.args.size() == 2) {
            const double terms = self(self,n.args[0]);
            if (terms > 0) {
                mpq_class power;
                if (!a.number(n.args[1],power) || power < 0 || power.get_den() != 1)
                    width = limit; // A spin-dependent reciprocal may require reopening the block.
                else width = std::min(limit,std::pow(terms,power.get_d()));
            }
        } else if (n.head == "ModelLegOrbit") {
            // The orbit can move this slot. Avoid materializing its permutations.
            width = 1;
            for (Id group : a.node(n.args.at(1)).args)
                for (std::size_t i = 2; i <= a.node(group).args.size(); ++i)
                    width = std::min(limit,width*i);
            width = std::min(limit,width*std::max(1.0,self(self,n.args.back())));
        } else if (n.head == "SpinorChain") {
            for (Id child : n.args) if (self(self,child) > 0) { width = 1; break; }
        }
        return memo.emplace(id,width).first->second;
    };
    return std::max(1.0,count(count,root));
}
Id sew_spin(Algebra& a, Id expr, Id momentum, Id mass, int twice_spin) {
    spin_sum engine{
        a, momentum, mass, twice_spin, a.atom("\"Upper\""), a.atom("\"Lower\""), a.atom("\"Angle\""), {}};
    return engine.apply(expr);
}
std::vector<Id> sew_vector_terms(Algebra& a, Id expr, Id momentum, Id mass, Id inverse_propagator) {
    if (mass == a.integer(0)) throw std::invalid_argument("a massive-vector current requires nonzero mass");
    if (expr == a.integer(0)) return {};
    spin_sum engine{a, momentum, mass, 2, a.atom("\"Upper\""), a.atom("\"Lower\""), a.atom("\"Angle\""), {}};
    return engine.project_terms(expr, inverse_propagator);
}
std::vector<Id> vector_projection_cache::project(Id expr) {
    if (mass == a.integer(0)) throw std::invalid_argument("a massive-vector current requires nonzero mass");
    if (expr == a.integer(0)) return {};
    spin_sum engine{a, momentum, mass, 2, a.atom("\"Upper\""), a.atom("\"Lower\""), a.atom("\"Angle\""), {}};
    return engine.project_terms(expr, inverse_propagator, this);
}
Id sew_vector_current(Algebra& a, Id expr, Id momentum, Id mass, Id inverse_propagator) {
    return a.add(sew_vector_terms(a, expr, momentum, mass, inverse_propagator));
}
} // namespace hepcat::generation
