#pragma once
#include "sewing_blocks.hpp"
#include "generation_current.hpp"
#include <algorithm>
#include <array>
#include <map>
#include <unordered_map>
#include <set>
#include <stdexcept>

namespace hepcat::generation {

// Use a common polarization spinor for every external adjoint of a given
// chirality. Strip their denominators over the WHOLE amplitude, including
// emissions directly on a massive line. Never mix frames across trees.
struct adjoint_frame {
    std::vector<int> sign;
    int plus = 0, minus = 0, emitter = 0;
    bool pure() const { return emitter == 0; }

    static std::optional<adjoint_frame> select(const matched_vertices& blocks,
            const std::vector<std::string>& p, const std::vector<plan>& plans) {
        if (blocks.adjoint_contacts.size() != 1) return {};
        const auto& [species, contact] = *blocks.adjoint_contacts.begin();
        if (contact != -2) return {};
        const model& m = blocks.vertices;
        adjoint_frame f;
        f.sign.push_back(0);
        int np = 0, nm = 0, matter = 0, balance = 0;
        for (int i = 1; i <= int(p.size()); ++i) {
            const auto& part = m.particle(p[i-1]);
            if (part.name == species) {
                if (part.spin2 != 2 || part.color != 8 || part.mass != "0") return {};
                bool pos = p[i-1] == species;
                f.sign.push_back(pos ? 1 : -1);
                if (pos) {
                    if (++np == 1) f.plus = i;
                } else if (++nm == 1) f.minus = i;
            } else {
                f.sign.push_back(0);
                if (part.color == 1) continue;
                if (part.color != 3 || part.spin2 != 1 || part.mass == "0") return {};
                balance += part.name == p[i-1] ? 1 : -1;
                if (++matter == 1) f.emitter = i;
            }
        }
        if (std::max(np, nm) < 3) return {};
        if (matter == 0) {
            if (np+nm != int(p.size()) || std::min(np,nm) < 3) return {};
        } else if (balance != 0) return {};
        // Each massive fundamental line must preserve its representation.
        // A gauge subtree can end on several such lines. They all have to
        // use the same reference for a given external helicity.
        std::set<std::string> flavors;
        std::set<std::size_t> checked;
        for (const auto& plan : plans) for (const auto& t : plan.terms) {
            for (const auto& v : t.vertices) {
                if (!checked.insert(v.row).second) continue;
                const auto& row = m.vertices()[v.row];
                if (row.pending_constructive_derivation) return {};
                if (row.legs.size() != 3) {
                    // A local scalar potential is independent of the gauge frame.
                    if (matter && row.legs.size() == 4 &&
                        std::all_of(row.legs.begin(), row.legs.end(), [&](const auto& leg) {
                            const auto& part = m.particle(leg);
                            return part.color == 1 && part.spin2 == 0;
                        }) && leg_independent_scalar(m.algebra(), row.factor) &&
                        leg_independent_scalar(m.algebra(), row.expression)) continue;
                    return {};
                }
                int adjoints = 0, fundamental = 0, conjugate = 0;
                for (const auto& leg : row.legs) {
                    const auto& part = m.particle(leg);
                    if (part.name == species) ++adjoints;
                    else if (part.color != 1) {
                        if (part.color != 3 || part.spin2 != 1 || part.mass == "0") return {};
                        flavors.insert(part.name);
                        if (part.name == leg) ++fundamental;
                        else ++conjugate;
                    }
                }
                if (adjoints == 3) continue;
                // A singlet subgraph never carries an adjoint polarization.
                // Its cubic vertices can include fermions and vectors as
                // well as scalars. Contacts still require a supported frame.
                if (matter && !adjoints && !fundamental && !conjugate) continue;
                if (!matter || fundamental != 1 || conjugate != 1) return {};
                if (adjoints && m.particle(row.legs.back()).name != species) return {};
            }
        }
        if (matter && flavors.empty()) return {};

        // Require the two minimal conjugate vertices on EVERY flavor
        // on every line, even for helicities not used in these plans.
        // A missing emission would invalidate the common Ward identity.
        Algebra a(&m.algebra());
        std::optional<Id> coupling;
        std::map<std::string, std::array<unsigned,2>> matched;
        for (std::size_t k=0; k<m.vertices().size(); ++k) {
            const auto& row = m.vertices()[k];
            if (row.legs.size() != 3) continue;
            const auto& first = m.particle(row.legs.front());
            if (m.particle(row.legs.back()).name != species ||
                (first.name != species && !flavors.count(first.name))) continue;
            if (row.pending_constructive_derivation || (coupling && *coupling != row.factor)) return {};
            coupling = row.factor;
            if (first.name == species) {
                const auto cubic = minimal_vector_cubic(m, vertex{k,{1,2,3}});
                if (!cubic || cubic->normalization != 1 ||
                    (cubic->first_slot+1)%3 != cubic->second_slot) return {};
                ++matched[species][cubic->angle];
                continue;
            }
            if (row.legs[0] != first.name || row.legs[1] != first.antiname) return {};
            const bool angle = row.legs[2] == species;
            const auto spin = [&](int i) {
                return a.call("Spinor",{a.atom("\"Spin\""),
                    a.atom(angle ? "\"Angle\"" : "\"Square\""),a.integer(i)});
            };
            const auto x = a.call(angle ? "ConstructiveDiagrams`xFactor" : "ConstructiveDiagrams`xTildeFactor",
                                  {a.integer(1),a.integer(2)});
            if (row.expression != a.mul({x,a.call("SpinorChain",{spin(1),spin(2)})})) return {};
            ++matched[first.name][angle];
        }
        if (matched.size() != flavors.size()+1) return {};
        for (const auto& item : matched)
            if (item.second[0]!=1 || item.second[1]!=1) return {};
        return f;
    }

    Id spinor(Algebra& a, int i, bool angle) const {
        return a.call("Spinor", {a.atom(i ? "\"Helicity\"" : "\"Common\""),
                                 a.atom(angle ? "\"Angle\"" : "\"Square\""), a.integer(i)});
    }
    Id ref(Algebra& a, bool angle) const { return spinor(a, angle ? minus : plus, angle); }
    Id alpha(Algebra& a, int i, bool angle) const {
        return a.call("SpinorChain", {ref(a, angle), spinor(a, i, angle)});
    }

    // Use the shorter side of <i|P|j] after dropping <ii> and [jj].
    // The complementary sum has a minus sign by momentum conservation.
    Id insertion(Algebra& a, Id left, Id right, const std::vector<Id>& labels) const {
        std::vector<Id> direct, other;
        for (int i=1; i<int(sign.size()); ++i) {
            const Id x = spinor(a,i,true), y = spinor(a,i,false);
            if (x == left || y == right) continue;
            const bool inside = std::find(labels.begin(),labels.end(),a.integer(i)) != labels.end();
            (inside ? direct : other).push_back(a.mul({a.call("SpinorChain",{left,x}),
                                                       a.call("SpinorChain",{y,right})}));
        }
        if (other.size() < direct.size()) return a.mul({a.integer(-1),a.add(std::move(other))});
        return a.add(std::move(direct));
    }

    Id helicity_invariant(Algebra& a) const {
        std::vector<Id> terms;
        const int hand = std::count(sign.begin(),sign.end(),1) < std::count(sign.begin(),sign.end(),-1) ? 1 : -1;
        for (int j=1; j<int(sign.size()); ++j) if (sign[j]==hand)
            for (int k=1; k<j; ++k) if (sign[k]==hand)
                terms.push_back(a.mul({a.integer(-1),
                        a.call("SpinorChain",{spinor(a,k,true),spinor(a,j,true)}),
                        a.call("SpinorChain",{spinor(a,k,false),spinor(a,j,false)})}));
        return a.add(std::move(terms));
    }

    // When every adjoint has the same helicity no opposite-helicity
    // reference exists. By the Ward identity the stripped sum is
    // F(Q) = A product_i <Q i>. At Q = |k> both sides vanish. Differentiate
    // once in direction p_s|k], with s a massive emitter, to
    // divide out that simple zero analytically. Keep the graph factored.
    Id tangent(Algebra& a, Id root, int k, bool angle) const {
        const Id q = ref(a,angle), base = spinor(a,k,angle), conjugate = spinor(a,k,!angle);
        const Id zero = a.integer(0), momentum = a.call("Mom", {a.integer(emitter)});
        using dual = std::pair<Id,Id>;
        std::unordered_map<Id, dual> cache;
        auto visit = [&](auto& self, Id id) -> dual {
            if (auto it = cache.find(id); it != cache.end()) return it->second;
            const auto& n = a.node(id);
            dual out{id, zero};
            if (n.head == "SpinorChain") {
                auto w = n.args;
                const bool left = w.front() == q, right = w.back() == q;
                if (left || right) {
                    if (left) w.front() = base;
                    if (right) w.back() = base;
                    out.first = w.size()==2 && w.front()==w.back() ? zero : a.call(n.head,w);
                    if (left) {
                        auto u = w;
                        u.front() = momentum;
                        u.insert(u.begin(), conjugate);
                        out.second = a.call(n.head, u);
                    }
                    if (right) {
                        w.back() = momentum;
                        w.push_back(conjugate);
                        out.second = a.add({out.second, a.mul({a.integer(-1),a.call(n.head,w)})});
                    }
                }
            } else if (n.head == "Times" || n.head == "Plus") {
                std::vector<Id> b, d;
                for (Id child : n.args) {
                    const auto pair = self(self, child);
                    b.push_back(pair.first);
                    d.push_back(pair.second);
                }
                if (b == n.args && std::all_of(d.begin(),d.end(),[zero](Id v){return v==zero;}))
                    return cache.emplace(id,out).first->second;
                if (n.head == "Plus") out = {a.add(b),a.add(d)};
                else {
                    for (std::size_t i=0; i<b.size(); ++i) if (d[i]!=zero) {
                        auto product = b;
                        product[i] = d[i];
                        d[i] = a.mul(std::move(product));
                    }
                    out = {a.mul(b),a.add(d)};
                }
            } else if (n.head == "Power") {
                const auto [value,slope] = self(self,n.args[0]);
                if (value != n.args[0] || slope != zero) {
                    const int power = a.leg(n.args[1]);
                    if (power <= 0) throw std::logic_error("non-polynomial adjoint frame");
                    out = {a.pow(value,power),a.mul({a.integer(power),a.pow(value,power-1),slope})};
                }
            }
            return cache.emplace(id, out).first->second;
        };
        return visit(visit,root).second;
    }

    Id finish(Algebra& a, Id sum) const {
        const int pivot = plus && minus ? 0 : (plus ? plus : minus);
        std::vector<Id> factors;
        for (int i=1; i<int(sign.size()); ++i) if (sign[i]) {
            const bool angle = sign[i] > 0;
            const Id den = i == pivot
                ? a.call("SpinorChain", {spinor(a,i,!angle),a.call("Mom",{a.integer(emitter)}),spinor(a,i,angle)})
                : pivot ? a.call("SpinorChain", {spinor(a,pivot,angle),spinor(a,i,angle)})
                        : alpha(a,i,angle);
            factors.push_back(a.pow(den,-1));
        }
        factors.push_back(pivot ? tangent(a,sum,pivot,plus!=0) : sum);
        return a.mul(std::move(factors));
    }
};
} // namespace hepcat::generation
