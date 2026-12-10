#include "transverse_expression.hpp"
#include "amplitude.hpp"
#include "high_energy_chart.hpp"
#include "pole_fit.hpp"
#include "validation_inventory.hpp"
#include "validation_color_polynomial.hpp"
#include <algorithm>
#include <array>
#include <cstdint>
#include <map>
#include <set>
#include <stdexcept>

namespace hepcat {
namespace {
using ids = std::vector<Id>;
struct linear_remainder {
    Id x, y;
};
struct unavailable : std::runtime_error {
    using std::runtime_error::runtime_error;
};
class transverse_shift {
  public:
    Algebra &a;
    Id zero, one, minus_one, half, angle_type, square_type;
    std::vector<Id> angle_end, square_end, weights;
    std::vector<int> spinor_legs;
    std::map<Id, int> transported;
    std::map<Id, ids> cache;
    std::set<Id> inverse_denominators;
    const transverse_expression_options &options;
    size_t chain_terms = 0;
    void budget() const {
        if (a.size() > options.max_arena_nodes)
            throw unavailable("Symbolic transverse trial used " + std::to_string(a.size()) +
                              " algebra nodes (budget " + std::to_string(options.max_arena_nodes) + ")");
    }

    transverse_shift(Algebra &tree, const std::vector<int> &spins,
                     const transverse_expression_options &limits)
        : a(tree), zero(a.integer(0)), one(a.integer(1)), minus_one(a.integer(-1)),
          half(a.exact(mpq_class(1, 2))), angle_type(a.atom("\"Angle\"")), square_type(a.atom("\"Square\"")),
          options(limits) {
        const int variant = static_cast<int>(options.shift_variant % 31);
        for (int i = 0; i < int(spins.size()); ++i)
            if (spins[i] == 1 || spins[i] == 2)
                spinor_legs.push_back(i + 1);
            else if (spins[i] != 0)
                throw unavailable("Only massive spins zero, one half and one are supported");
        if (spinor_legs.size() < 2)
            throw unavailable("need at least two distinct external spinor anchors");
        int k = 0;
        for (int i = 0; i < int(spins.size()); ++i) {
            int l = spins[i] ? i + 1 : spinor_legs[((k++) + variant) % spinor_legs.size()];
            angle_end.push_back(spin(angle_type, l));
            square_end.push_back(spins[i] ? spin(square_type, l) : a.call("Transported", {a.integer(i + 1)}));
            if (!spins[i])
                transported.emplace(square_end.back(), i);
        }
        weights.assign(spins.size(), zero);
        // A five-column matrix of rank four annihilates its vector of signed
        // four-column minors. Combine one null relation per non-pivot leg.
        for (int free = 4; free < int(weights.size()); ++free) {
            std::array<int, 5> K{0, 1, 2, 3, free};
            for (int k = 0; k < 5; ++k) {
                std::vector<int> t;
                for (int j = 0; j < 5; ++j)
                    if (j != k)
                        t.push_back(K[j]);
                auto d = minor4(t[0], t[1], t[2], t[3]);
                weights[K[k]] =
                    a.add({weights[K[k]], a.mul({a.integer((free - 3 + variant) * (k % 2 ? -1 : 1)), d})});
            }
        }
        for (auto x : weights)
            if (x == zero)
                throw unavailable("degenerate cofactors");
    }
    Id spin(Id ch, int leg) { return a.call("Spinor", {a.atom("\"Spin\""), ch, a.integer(leg)}); }
    Id mom(int l) { return a.call("Mom", {a.integer(l)}); }
    // Both free vector slots are evaluated on the same coherent state.
    // A lower product can contain a gauge reference from a cut photon; choose
    // a fixed external vector spinor before dividing the sewn numerator.
    Id coherent_end(Id e) {
        const auto &n = a.node(e);
        if (n.head != "Spinor" || n.args.size() < 3)
            throw unavailable("Expected an external spinor endpoint");
        if (a.node(n.args[0]).head == "\"Xi\"" && (n.args.size() == 3 || n.args.size() == 4)) {
            const auto ch = n.args[1];
            if (ch != angle_type && ch != square_type)
                throw unavailable("Unknown reference chirality");
            const auto text = a.format(n.args[2]);
            uint64_t seed = 14695981039346656037ULL;
            for (unsigned char c : text)
                seed = (seed ^ c) * 1099511628211ULL;
            const int leg = spinor_legs[(seed + options.shift_variant) % spinor_legs.size()];
            return spin(ch, leg);
        }
        if (n.args.size() == 5 && a.node(n.args[0]).head == "\"Spin\"" &&
            a.node(n.args[1]).head == "\"Upper\"") {
            const auto &index = a.node(n.args[4]);
            const auto label = a.leg(n.args[3]);
            if ((index.head == "VectorSpinIndex" || index.head == "ConstructiveDiagrams`VectorSpinIndex") &&
                index.args.size() == 2 && a.leg(index.args[0]) == label &&
                (a.leg(index.args[1]) == 1 || a.leg(index.args[1]) == 2))
                return spin(n.args[2], label);
        }
        return e;
    }
    bool angle(Id e) {
        if (transported.count(e))
            return false;
        const auto &n = a.node(e);
        if (n.head != "Spinor" || n.args.size() != 3 || a.node(n.args[0]).head != "\"Spin\"" ||
            (n.args[1] != angle_type && n.args[1] != square_type))
            throw unavailable("Expected a coherent massive spinor endpoint: " + a.format(e));
        int leg = a.leg(n.args[2]);
        if (leg < 1 || size_t(leg) > weights.size() || transported.count(square_end[leg - 1]))
            throw unavailable("Expected a nonscalar external spinor");
        return n.args[1] == angle_type;
    }
    Id chain(ids q) {
        if (q.size() == 2 && q.front() == q.back())
            return zero;
        auto l = transported.find(q.front()), r = transported.find(q.back());
        bool rev = r != transported.end();
        // The auxiliary square spinor on scalar leg i is its momentum
        // acting on the anchor angle spinor. Transpose at a right endpoint.
        if (l != transported.end()) {
            int i = l->second;
            q.front() = mom(i + 1);
            q.insert(q.begin(), angle_end[i]);
        }
        if (rev) {
            int i = r->second;
            q.back() = mom(i + 1);
            q.push_back(angle_end[i]);
        }
        Id t = a.call("SpinorChain", q);
        return rev ? a.mul({minus_one, t}) : t;
    }
    // Signed four-column minor of the null matrices |a_i>[b_i|. The
    // two bracket products avoid constructing Lorentz components or coordinates.
    Id minor4(int i, int j, int k, int l) {
        auto t = [&](int x, int y) {
            return a.mul({chain({angle_end[x], angle_end[j]}), chain({square_end[i], square_end[x]}),
                          chain({angle_end[i], angle_end[y]}), chain({square_end[y], square_end[j]})});
        };
        return a.add({t(k, l), a.mul({minus_one, t(l, k)})});
    }
    std::vector<int> indices(Id x) {
        auto &n = a.node(x);
        if (n.head == "Mom" && n.args.size() == 1)
            return indices(n.args[0]);
        auto one = [&](Id l) {
            int i = a.leg(l);
            if (i < 1 || size_t(i) > weights.size())
                throw unavailable("Momentum uses a nonexternal leg");
            return i - 1;
        };
        if (n.head == "Multiparticle") {
            std::vector<int> legs;
            for (auto l : n.args)
                legs.push_back(one(l));
            return legs;
        }
        return {one(x)};
    }
    Id twice_shift_dot_shift(int i, int j) {
        if (i == j)
            return zero;
        return a.mul({minus_one, chain({angle_end[i], angle_end[j]}), chain({square_end[i], square_end[j]}),
                      weights[i], weights[j]});
    }
    Id twice_shift_dot_momentum(int i, int j) {
        if (i == j)
            return zero;
        return a.mul({weights[i], chain({square_end[i], mom(j + 1), angle_end[i]})});
    }
    ids invariant(Id value, std::vector<int> is) {
        ids linear, quadratic;
        for (size_t i = 0; i < is.size(); ++i)
            for (size_t j = 0; j < is.size(); ++j)
                if (i != j) {
                    linear.push_back(twice_shift_dot_momentum(is[i], is[j]));
                    if (i < j)
                        quadratic.push_back(twice_shift_dot_shift(is[i], is[j]));
                }
        return {value, a.add(linear), a.add(quadratic)};
    }
    void expand(const ids &word, size_t k, ids head, Id coefficient, size_t power, std::vector<ids> &terms,
                size_t last_moving = SIZE_MAX) {
        if (k == word.size() - 1) {
            if (++chain_terms > options.max_chain_terms)
                throw unavailable("Too many rank-one insertions in a single chain");
            budget();
            head.push_back(word.back());
            terms[power].push_back(a.mul({coefficient, chain(head)}));
            return;
        }
        auto more = head;
        more.push_back(word[k]);
        expand(word, k + 1, std::move(more), coefficient, power, terms, last_moving);
        if (k > last_moving)
            return;
        bool useA = angle(head.front()) == (head.size() % 2 == 1);
        for (int i : indices(word[k])) {
            auto first = head;
            first.push_back(useA ? angle_end[i] : square_end[i]);
            auto c = a.mul({coefficient, weights[i], chain(std::move(first))});
            if (c != zero)
                expand(word, k + 1, {useA ? square_end[i] : angle_end[i]}, c, power + 1, terms, last_moving);
        }
    }
    const ids &primitive(Id x) {
        if (auto hit = cache.find(x); hit != cache.end())
            return hit->second;
        auto &n = a.node(x);
        ids val{x};
        if (n.head == "PropDen") {
            if (n.args.size() != 2)
                throw unavailable("Expected a zero-width physical propagator");
            val = invariant(x, indices(n.args[0]));
        } else if (n.head == "MomProd" && n.args.size() == 2) {
            auto u = indices(n.args[0]), v = indices(n.args[1]);
            ids b, d;
            for (auto i : u)
                for (auto j : v) {
                    b.push_back(twice_shift_dot_momentum(i, j));
                    b.push_back(twice_shift_dot_momentum(j, i));
                    d.push_back(twice_shift_dot_shift(i, j));
                }
            val = {x, a.mul({half, a.add(b)}), a.mul({half, a.add(d)})};
        } else if (n.head == "SpinorTrace") {
            if (n.args.empty() || n.args.size() % 2)
                throw unavailable("Expected a nonempty even chiral momentum trace");
            // Mark the first replaced momentum in the trace. Cyclicity opens
            // rank-one q=|a>[b| into one chain with endpoints b and a. An
            // adjugate q instead opens the opposite chirality. Earlier insertions
            // stay unshifted so that every term is generated exactly once.
            std::vector<ids> terms(n.args.size() + 1);
            terms[0].push_back(x);
            chain_terms = 0;
            for (size_t k = 0; k < n.args.size(); ++k) {
                for (int i : indices(n.args[k])) {
                    auto left = k % 2 ? angle_end[i] : square_end[i];
                    auto right = k % 2 ? square_end[i] : angle_end[i];
                    ids word{left};
                    for (size_t j = 1; j < n.args.size(); ++j)
                        word.push_back(n.args[(k + j) % n.args.size()]);
                    word.push_back(right);
                    expand(word, 1, {left}, weights[i], 1, terms, n.args.size() - 1 - k);
                }
            }
            val.clear();
            for (auto &row : terms)
                val.push_back(a.add(std::move(row)));
        } else if (n.head == "SpinorChain") {
            if (n.args.size() < 2)
                throw unavailable("Empty spinor chain");
            auto word = n.args;
            word.front() = coherent_end(word.front());
            word.back() = coherent_end(word.back());
            const bool angle_left = angle(word.front()), angle_right = angle(word.back());
            if ((angle_left == angle_right) != (n.args.size() % 2 == 0))
                throw unavailable("Inconsistent spinor-chain chirality");
            chain_terms = 0;
            std::vector<ids> coefficient(n.args.size() - 1);
            expand(word, 1, {word.front()}, one, 0, coefficient);
            val = {};
            for (auto groups : coefficient)
                val.push_back(a.add(groups));
        } else if (n.head == "Mandelstahm") {
            std::vector<int> t;
            for (auto j : n.args) {
                auto leg = indices(j);
                t.insert(t.end(), leg.begin(), leg.end());
            }
            val = invariant(x, t);
        } else if (n.head != "Mass" && !validation_detail::color_head(validation_detail::short_head(n)) &&
                   !leg_independent_scalar(a, x))
            throw unavailable("Unsupported shifted primitive: " + n.head);
        return cache.emplace(x, std::move(val)).first->second;
    }
};
// Select the coefficient of the simple pole in the sewn lower product.
// Do this before any quotient arithmetic, including for poles within a sum.
Id cut_numerator(transverse_shift &s, Id x, Id cut) {
    auto &a = s.a;
    auto partition = [&](Id v) {
        auto side = s.indices(a.node(v).args[0]);
        std::sort(side.begin(), side.end());
        std::vector<int> complement;
        for (int i = 0; i < int(s.weights.size()); ++i)
            if (!std::binary_search(side.begin(), side.end(), i))
                complement.push_back(i);
        return std::min(side, complement);
    };
    const auto wanted = partition(cut);
    std::map<Id, std::pair<int, Id>> seen;
    auto visit = [&](auto &self, Id id) -> std::pair<int, Id> {
        if (auto t = seen.find(id); t != seen.end())
            return t->second;
        auto &n = a.node(id);
        std::pair<int, Id> val{0, id};
        mpq_class k;
        if (n.head == "PropDen" && n.args.size() == 2 && n.args[1] == a.node(cut).args[1] &&
            partition(id) == wanted)
            val = {1, s.one};
        else if (n.head == "Plus") {
            int lowest = 999;
            ids terms;
            for (auto i : n.args) {
                auto child = self(self, i);
                if (child.first < lowest) {
                    lowest = child.first;
                    terms.clear();
                }
                if (child.first == lowest)
                    terms.push_back(child.second);
            }
            val = {lowest, a.add(terms)};
            if (val.second == s.zero)
                throw unavailable("Cancellation exposes an undetermined subleading cut term");
        } else if (n.head == "Times") {
            ids terms;
            for (auto i : n.args) {
                auto child = self(self, i);
                val.first += child.first;
                terms.push_back(child.second);
            }
            val.second = a.mul(terms);
        } else if (n.head == "Power" && a.number(n.args[1], k) && k.get_den() == 1) {
            auto child = self(self, n.args[0]);
            if (!k.get_num().fits_slong_p() || abs(k) > 1000 || abs(child.first) > 1000)
                throw unavailable("Cut valuation exceeds supported degree");
            long exponent = k.get_num().get_si();
            val = {int(exponent) * child.first, a.pow(child.second, exponent)};
        }
        return seen[id] = val;
    };
    auto val = visit(visit, x);
    if (val.first != -1)
        throw unavailable("The sewn product has no explicit simple pole in its declared channel");
    return val.second;
}
// Work in the quotient by D(z)=d0+d1*z+d2*z^2. A pair is x+y*z.
// In a quadratic quotient z*z=p+q*z; in a linear quotient substitute
// its one root directly. No square roots of kinematics are introduced.
class cut_quotient {
  public:
    transverse_shift &s;
    Algebra &a;
    Id zero, one, minus, p, q;
    linear_remainder t;
    std::map<Id, linear_remainder> cache;
    cut_quotient(transverse_shift &direction, Id cut)
        : s(direction), a(s.a), zero(s.zero), one(s.one), minus(s.minus_one) {
        auto d = s.primitive(cut);
        if (d.size() != 3)
            throw unavailable("Expected a polynomial shifted propagator");
        if (d[2] == zero) {
            if (d[1] == zero)
                throw unavailable("stationary cut");
            p = q = zero;
            t = {a.mul({minus, d[0], a.pow(d[1], -1)}), zero};
        } else {
            auto m = a.mul({minus, a.pow(d[2], -1)});
            p = a.mul({m, d[0]});
            q = a.mul({m, d[1]});
            t = {zero, one};
        }
    }
    linear_remainder plus(linear_remainder u, linear_remainder v) {
        return {a.add({u.x, v.x}), a.add({u.y, v.y})};
    }
    linear_remainder times(linear_remainder u, linear_remainder v) {
        auto h = a.mul({u.y, v.y});
        return {a.add({a.mul({u.x, v.x}), a.mul({h, p})}),
                a.add({a.mul({u.x, v.y}), a.mul({u.y, v.x}), a.mul({h, q})})};
    }
    linear_remainder inverse(linear_remainder u) {
        if (u.y == zero) {
            s.inverse_denominators.insert(u.x);
            return {a.pow(u.x, -1), zero};
        }
        auto h = a.add({u.x, a.mul({q, u.y})});
        auto norm = a.add({a.mul({u.x, h}), a.mul({minus, p, a.pow(u.y, 2)})});
        s.inverse_denominators.insert(norm);
        auto d = a.pow(norm, -1);
        return {a.mul({d, h}), a.mul({minus, d, u.y})};
    }
    linear_remainder power(linear_remainder u, long k) {
        if (k < 0) {
            u = inverse(u);
            k = -k;
        }
        linear_remainder r{one, zero};
        while (k) {
            if (k % 2)
                r = times(r, u);
            k /= 2;
            if (k)
                u = times(u, u);
        }
        return r;
    }
    linear_remainder eval(Id x) {
        s.budget();
        if (auto it = cache.find(x); it != cache.end())
            return it->second;
        auto &n = a.node(x);
        linear_remainder r{zero, zero};
        mpq_class k;
        if (n.head == "Plus") {
            ids independent, linear;
            independent.reserve(n.args.size());
            linear.reserve(n.args.size());
            for (auto c : n.args) {
                auto term = eval(c);
                independent.push_back(term.x);
                linear.push_back(term.y);
            }
            r = {a.add(std::move(independent)), a.add(std::move(linear))};
        } else if (n.head == "Times") {
            r = {one, zero};
            for (auto c : n.args)
                r = times(r, eval(c));
        } else if (n.head == "Power" && a.number(n.args[1], k) && k.get_den() == 1) {
            if (!k.get_num().fits_slong_p() || abs(k) > 1000)
                throw unavailable("Unsupported shift power");
            long exponent = k.get_num().get_si();
            if (a.node(n.args[0]).head == "Mom") {
                if (exponent % 2)
                    throw unavailable("Expected a scalar even momentum power");
                auto base = n.args[0];
                auto coefficients = s.invariant(a.pow(base, 2), s.indices(base));
                for (auto i = coefficients.rbegin(); i != coefficients.rend(); ++i)
                    r = plus(times(r, t), {*i, zero});
                r = power(r, exponent / 2);
            } else {
                r = power(eval(n.args[0]), exponent);
            }
        } else {
            const auto &v = s.primitive(x);
            for (auto i = v.rbegin(); i != v.rend(); ++i)
                r = plus(times(r, t), {*i, zero});
        }
        return cache.emplace(x, r).first->second;
    }
};
} // namespace

transverse_expression_result reconstruct_transverse_expression(const amplitude &process,
                                                               const model &vertices,
                                                               const transverse_expression_options &options) {
    transverse_expression_result result;
    try {
        if (!options.vanishing_boundary)
            throw unavailable("Requires an explicit vanishing transverse boundary assumption");
        if (vertices.is_feynman() || process.particles().size() < 5 || process.particles().size() > 12)
            throw unavailable("Expected five to twelve external legs from a constructive model");
        std::vector<int> spins;
        for (auto &leg : process.particles()) {
            const auto &p = vertices.particle(leg);
            if (p.mass == "0" || p.spin2 < 0 || p.spin2 > 2 ||
                (p.color != 1 && std::abs(p.color) != 3 && p.color != 8))
                throw unavailable("Supported external states are fully massive with spin at most one and "
                                  "SU(3) color singlet, triplet, antitriplet or octet");
            spins.push_back(p.spin2);
        }
        if (std::count_if(spins.begin(), spins.end(), [](int spin) { return spin != 0; }) < 2)
            throw unavailable("At least two external spinor anchors are required");
        for (const auto &vertex : vertices.vertices())
            if (vertex.legs.size() == spins.size() &&
                std::is_permutation(vertex.legs.begin(), vertex.legs.end(), process.particles().begin()))
                throw unavailable(
                    "A full-multiplicity elementary vertex requires independent boundary information");
        if (!process.factorization_products_generated())
            throw unavailable("Generate the signed factorization products first");
        Algebra a;
        std::vector<Id> masses;
        for (auto &m : process.external_masses())
            masses.push_back(a.parse(m));
        a.setKinematics(masses, {});
        auto inv = validation_detail::validation_inventory(
            a, process, amp_expression("0", process.external_masses()), false);
        transverse_shift shift(a, spins, options);
        shift.budget();
        std::vector<Id> terms, roots = masses;
        std::vector<ids> divisors;
        for (const auto &cut : inv.channels) {
            if (cut.target == shift.zero)
                continue;
            if (!cut.supplied)
                throw unavailable("Missing signed lower product");
            auto numerator = cut_numerator(shift, cut.target, cut.propagator);
            roots.push_back(cut.propagator);
            roots.push_back(cut.target);
            cut_quotient chart(shift, cut.propagator);
            auto reduced = chart.eval(numerator);
            terms.push_back(a.mul({reduced.x, a.pow(cut.propagator, -1)}));
            divisors.push_back(shift.primitive(cut.propagator));
            ++result.cuts;
        }
        if (terms.empty())
            throw unavailable("No nonzero signed residues to reconstruct");
        auto answer = a.add(terms);
        shift.budget();
        // Certify at a regular exact external point that the chosen shift moves every
        // requested pole, that each cut has simple roots, and that cuts do not
        // share a root. A nonzero witness excludes an identically singular choice.
        std::vector<std::vector<Id>> witnesses;
        auto require_nonzero = [&](Id guard) {
            if (guard == shift.zero)
                throw unavailable("Degenerate shift divisor or coincident poles");
            Id reciprocal = a.pow(guard, -1);
            witnesses.push_back({reciprocal, reciprocal});
        };
        auto sub = [&](Id x, Id y) { return a.add({x, a.mul({shift.minus_one, y})}); };
        for (Id denominator : shift.inverse_denominators)
            require_nonzero(denominator);
        for (Id weight : shift.weights)
            require_nonzero(weight);
        for (size_t i = 0; i < divisors.size(); ++i) {
            auto d = divisors[i];
            require_nonzero(d[0]);
            require_nonzero(d[2] == shift.zero ? d[1] : d[2]);
            if (d[2] != shift.zero)
                require_nonzero(sub(a.pow(d[1], 2), a.mul({a.integer(4), d[0], d[2]})));
            for (size_t j = 0; j < i; ++j) {
                auto e = divisors[j];
                auto minors = [&](int r, int s) { return sub(a.mul({d[r], e[s]}), a.mul({d[s], e[r]})); };
                if (d[2] == shift.zero && e[2] == shift.zero)
                    require_nonzero(minors(1, 0));
                else {
                    require_nonzero(sub(a.pow(minors(2, 0), 2), a.mul({minors(2, 1), minors(1, 0)})));
                }
            }
            shift.budget();
        }
        const auto parameter_points = pole_fit::model_points(a, vertices, roots, {1009});
        if (parameter_points.empty())
            throw unavailable("Model parameters have no supported exact regularity point");
        const auto &bindings = parameter_points.front();
        for (unsigned sample = 995; sample < 1007 && !result.regularity_witnesses; ++sample)
            try {
                if (equal_at_external_point(a, witnesses, sample, bindings))
                    ++result.regularity_witnesses;
            } catch (const residue_singular &) {
            }
        if (!result.regularity_witnesses)
            throw unavailable("No exact regular witness for this transverse direction");
        std::set<Id> visited;
        auto walk = [&](auto &self, Id x) -> void {
            if (!visited.insert(x).second)
                return;
            for (auto i : a.node(x).args)
                self(self, i);
        };
        walk(walk, answer);
        result.unique_nodes = visited.size();
        result.expanded_nodes = a.cost(answer);
        result.expression.emplace(a, answer, process.external_masses());
        result.detail =
            "Coherent-spin expression with a witnessed regular shift. Full signed validation is separate.";
    } catch (const unavailable &e) {
        result.detail = e.what();
    } catch (const residue_unsupported &e) {
        result.detail = e.what();
    } catch (const std::domain_error &e) {
        result.detail = e.what();
    }
    return result;
}
} // namespace hepcat
