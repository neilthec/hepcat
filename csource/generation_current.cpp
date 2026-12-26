#include "generation_current.hpp"
#include <algorithm>
#include <array>
#include <stdexcept>
#include <unordered_map>

namespace hepcat::generation {
namespace {
std::string short_head(const Node& n) {
    const auto pos = n.head.find_last_of('`');
    return n.head.substr(pos == std::string::npos ? 0 : pos + 1);
}
bool model_scalar(const Algebra& a, Id id) {
    const auto& node = a.node(id);
    if (!node.compound || node.head == "ModelParameter") return true;
    if (node.head != "Rational" && node.head != "Plus" && node.head != "Times" && node.head != "Power")
        return false;
    return std::all_of(node.args.begin(),node.args.end(),[&](Id child){ return model_scalar(a,child); });
}
bool color_head(const std::string& h) {
    return h == "ColorDelta" || h == "ColorGenerator" || h == "ColorStructure" || h == "ColorTrace";
}

bool contains_color(const Algebra& a, Id expr) {
    const auto& n = a.node(expr);
    return color_head(short_head(n)) ||
           std::any_of(n.args.begin(), n.args.end(), [&](Id x) { return contains_color(a, x); });
}
int representation(const model& m, const std::string& name) {
    const auto& p = m.particle(name);
    if (p.color != 1 && p.color != 8 && std::abs(p.color) != 3)
        throw std::invalid_argument("unsupported SU(3) representation for " + name);
    return std::abs(p.color) == 3 && name == p.antiname && p.name != p.antiname ? -p.color : p.color;
}

Id index_for(Algebra& a, const term& t, int slot, int rep, std::size_t n) {
    if (std::abs(rep) == 1) throw std::invalid_argument("color index on a singlet");
    if (slot > 0) return a.call("ConstructiveDiagrams`ColorIndex", {a.integer(slot)});
    auto cut = t.edges.at(-slot - 1).legs;
    std::vector<int> rest;
    for (std::size_t k = 1; k <= n; ++k)
        if (!std::binary_search(cut.begin(), cut.end(), int(k))) rest.push_back(int(k));
    if (rest.size() < cut.size() || (rest.size() == cut.size() && rest < cut)) cut = std::move(rest);
    std::vector<Id> labels;
    for (int k : cut)
        labels.push_back(a.integer(k));
    return a.call("ConstructiveDiagrams`Private`colorInternalIndex",
                  {a.call("List", labels), a.integer(std::abs(rep))});
}

// Certify antisymmetry before attaching an adjoint structure constant. All
// three-point pure-gauge bracket monomials can be checked by swapping the
// equal bosonic slots and canonically orienting their brackets.
Id permuted_brackets(Algebra& a, Id expr, int from, int to) {
    const auto& n = a.node(expr);
    if (!n.compound || n.head == "ModelParameter") return expr;
    if (n.head == "Spinor" && n.args.size() == 3) {
        auto args = n.args;
        if (a.leg(args[2]) == from)
            args[2] = a.integer(to);
        else if (a.leg(args[2]) == to)
            args[2] = a.integer(from);
        return a.call(n.head, std::move(args));
    }
    if (n.head == "SpinorChain" && n.args.size() != 2)
        throw std::invalid_argument("explicit adjoint color tensor required for this vertex");
    std::vector<Id> v;
    for (auto c : n.args)
        v.push_back(permuted_brackets(a, c, from, to));
    if (n.head == "SpinorChain" && v.front() > v.back()) {
        std::swap(v.front(), v.back());
        return a.mul({a.integer(-1), a.call(n.head, std::move(v))});
    }
    return a.call(n.head, std::move(v));
}
bool antisymmetric(Algebra& a, const model& m, const model_vertex& v) {
    bool swapped = false;
    const auto original = permuted_brackets(a, v.expression, 0, 0);
    for (int i = 0; i < 3; ++i)
        for (int j = i + 1; j < 3; ++j)
            if (v.legs[i] == v.legs[j] && !(m.particle(v.legs[i]).spin2 % 2)) {
                swapped = true;
                if (a.add({original, permuted_brackets(a, v.expression, i + 1, j + 1)}) != a.integer(0))
                    return false;
            }
    return swapped && original != a.integer(0);
}
} // namespace

// Detect the one-derivative three-vector amplitude from its spinor word:
// [ab]^3/([bc][ca]) or its angle conjugate, up to a scalar normalization.
// An independent higher-derivative three-vector operator has different weights.
std::optional<vector_cubic> minimal_vector_corner(const model& source, const generation::vertex& vertex,
                           const std::vector<int>& light) {
    if (vertex.slots.size() != 3) return {};
    const auto internal = std::count_if(vertex.slots.begin(),vertex.slots.end(),[](int s){ return s < 0; });
    if (light.empty()) {
        if (internal != 3) return {};
    } else if (light.size() != 2 || internal != 1 ||
               std::find(vertex.slots.begin(),vertex.slots.end(),light[0]) == vertex.slots.end() ||
               std::find(vertex.slots.begin(),vertex.slots.end(),light[1]) == vertex.slots.end()) return {};
    return minimal_vector_cubic(source, vertex);
}

std::optional<vector_cubic> minimal_vector_cubic(const model& source, const generation::vertex& vertex) {
    if (vertex.slots.size() != 3) return {};
    const auto& row = source.vertices()[vertex.row];
    for (const auto& name : row.legs) {
        const auto& p = source.particle(name);
        if (p.mass != "0" || p.spin2 != 2) return {};
    }
    const auto& a = source.algebra();
    if (!model_scalar(a,row.factor)) return {};
    using pair = std::pair<int,int>;
    std::map<pair,int> degrees;
    std::string chirality;
    mpq_class normalization = 1;
    auto count = [&](auto& self, Id id, int power) -> bool {
        const auto& word = a.node(id);
        mpq_class n;
        if (a.number(id,n)) {
            if (n == 0 || std::abs(power) > 9) return false;
            for (int i=0; i<std::abs(power); ++i) {
                if (power > 0) normalization *= n; else normalization /= n;
            }
            return true;
        }
        if (word.head == "Power" && word.args.size() == 2) {
            if (!a.number(word.args[1],n) || n.get_den() != 1 || abs(n) > 3 || std::abs(power) > 3) return false;
            return self(self,word.args[0],power*n.get_num().get_si());
        }
        if (word.head == "Times")
            return std::all_of(word.args.begin(),word.args.end(),[&](Id v){ return self(self,v,power); });
        if (word.head != "SpinorChain" || word.args.size() != 2) return false;
        int labels[2];
        for (unsigned i = 0; i < 2; ++i) {
            const auto& e = a.node(word.args[i]);
            if (e.head != "Spinor" || e.args.size() != 3 || a.node(e.args[0]).head != "\"Helicity\"") return false;
            const auto& h = a.node(e.args[1]).head;
            if ((h != "\"Angle\"" && h != "\"Square\"") || (!chirality.empty() && h != chirality)) return false;
            chirality = h;
            labels[i] = a.leg(e.args[2]);
            if (labels[i] < 1 || labels[i] > 3) return false;
        }
        if (labels[0] == labels[1]) return false;
        if (labels[0] > labels[1] && power % 2) normalization = -normalization;
        degrees[std::minmax(labels[0],labels[1])] += power;
        return true;
    };
    if (!count(count,row.expression,1) || degrees.size() != 3) return {};
    int i=0, j=0;
    for (const auto& [slots, power] : degrees) {
        if (power == 3 && !i) { i=slots.first; j=slots.second; }
        else if (power != -1) return {};
    }
    if (!i) return {};
    const int k = 6-i-j;
    // Restore the oriented word [ij]^3/([jk][ki]) from sorted brackets.
    if ((j>k) != (k>i)) normalization = -normalization;
    return vector_cubic{i-1,j-1,chirality=="\"Angle\"",normalization};
}

std::optional<Id> massive_vector_cubic_factor(Algebra& a, const model& source, const model_vertex& row) {
    if (row.legs.size() != 3 || !model_scalar(a,row.factor)) return {};
    Id polynomial = row.expression;
    std::vector<Id> prefactor;
    if (a.node(polynomial).head == "Times") {
        std::optional<Id> spin_polynomial;
        for (Id f : a.node(polynomial).args) {
            if (model_scalar(a,f)) prefactor.push_back(f);
            else if (!spin_polynomial) spin_polynomial = f;
            else return {};
        }
        if (!spin_polynomial) return {};
        polynomial = *spin_polynomial;
    }
    const auto& sum = a.node(polynomial);
    if (sum.head != "Plus" || sum.args.size() != 6) return {};
    std::array<Id,3> masses;
    for (int slot=0; slot<3; ++slot) {
        const auto& p = source.particle(row.legs[slot]);
        if (p.spin2 != 2 || p.mass == "0") return {};
        masses[slot] = a.parse(p.mass);
    }
    // Orient the three edges as 12, 23, 31. A minimal cubic has precisely
    // the six mixed-chirality triangles. The mass opposite the odd bracket
    // multiplies the same scalar coefficient in every triangle.
    std::optional<Id> coefficient;
    std::array<bool,8> seen{};
    for (Id term : sum.args) {
        const auto& product = a.node(term);
        if (product.head != "Times") return {};
        int edges = 0, angles = 0, sign = 1;
        std::vector<Id> scalars;
        for (Id factor : product.args) {
            const auto& bracket = a.node(factor);
            if (bracket.head != "SpinorChain") {
                if (!model_scalar(a,factor)) return {};
                scalars.push_back(factor);
                continue;
            }
            if (bracket.args.size() != 2) return {};
            const auto& l = a.node(bracket.args[0]);
            const auto& r = a.node(bracket.args[1]);
            if (l.head != "Spinor" || r.head != "Spinor" || l.args.size() != 3 || r.args.size() != 3 ||
                l.args[0] != a.atom("\"Spin\"") || l.args[0] != r.args[0] || l.args[1] != r.args[1]) return {};
            const bool angle = l.args[1] == a.atom("\"Angle\"");
            if (!angle && l.args[1] != a.atom("\"Square\"")) return {};
            int i = a.leg(l.args[2])-1, j = a.leg(r.args[2])-1;
            if (i < 0 || i > 2 || j < 0 || j > 2 || i == j) return {};
            if (j != (i+1)%3) { std::swap(i,j); sign = -sign; }
            const int bit = 1 << i;
            if (edges & bit) return {};
            edges |= bit;
            if (angle) angles |= bit;
        }
        if (edges != 7 || angles == 0 || angles == 7 || seen[angles]) return {};
        seen[angles] = true;
        const bool first = (angles & 1) != 0, second = (angles & 2) != 0, third = (angles & 4) != 0;
        const int odd_edge = first == second ? 2 : (first == third ? 1 : 0);
        scalars.push_back(a.integer(sign));
        scalars.push_back(a.pow(masses[(odd_edge+2)%3],-1));
        const Id value = a.mul(std::move(scalars));
        if (coefficient && value != *coefficient) return {};
        coefficient = value;
    }
    prefactor.push_back(*coefficient);
    return a.mul(std::move(prefactor));
}

Id relabel_color(Algebra& a, const model& m, const term& t, std::size_t vi, Id expr,
                 const std::vector<std::string>& p) {
    const auto& n = a.node(expr);
    const auto& v = t.vertices.at(vi);
    const auto& row = m.vertices().at(v.row);
    auto h = short_head(n);
    if (h == "ColorIndex" && n.args.size() == 1) {
        auto i = a.leg(n.args[0]);
        if (i < 1 || std::size_t(i) > v.slots.size()) throw std::invalid_argument("color slot out of range");
        return index_for(a, t, v.slots[i - 1], representation(m, row.legs[i - 1]), p.size());
    }
    if ((h == "ColorInternalIndex" || h == "colorInternalIndex") && n.args.size() == 2) {
        auto namespaced = a.call("List", {a.atom("\"modelColor\""), a.integer(vi + 1), n.args[0]});
        return a.call("ConstructiveDiagrams`Private`colorInternalIndex", {namespaced, n.args[1]});
    }
    if (!color_head(h)) throw std::invalid_argument("unrecognized saved color tensor " + n.head);
    std::vector<Id> indices;
    for (Id c : n.args)
        indices.push_back(relabel_color(a, m, t, vi, c, p));
    return a.call("ConstructiveDiagrams`" + h, std::move(indices));
}

Id vertex_color(Algebra& a, const model& m, const term& t, std::size_t vi, const std::vector<std::string>& p) {
    const auto& v = t.vertices.at(vi);
    const auto& row = m.vertices().at(v.row);
    // A calculated zero has no color tensor to infer. Keep the intermediate
    // state in the channel inventory, including when a different state on
    // the same pole contributes. Missing amplitudes are handled separately.
    if (row.expression == a.integer(0) || row.factor == a.integer(0)) return a.integer(0);
    if (std::all_of(row.legs.begin(), row.legs.end(),
                    [&](const auto& name) { return m.particle(name).color == 1; }))
        return a.integer(1);
    if (contains_color(a, row.expression) || contains_color(a, row.factor)) return a.integer(1);
    std::vector<int> reps;
    std::vector<Id> indices;
    for (std::size_t i = 0; i < v.slots.size(); ++i) {
        int rep = representation(m, row.legs[i]);
        if (rep != 1) {
            reps.push_back(rep);
            indices.push_back(index_for(a, t, v.slots[i], rep, p.size()));
        }
    }
    if (reps.size() == 2 && ((std::abs(reps[0]) == 3 && reps[1] == -reps[0]) || (reps[0] == 8 && reps[1] == 8)))
        return a.call("ConstructiveDiagrams`ColorDelta", indices);
    if (reps.size() == 3) {
        if (reps == std::vector<int>{8, 8, 8} && row.legs.size() == 3 && antisymmetric(a, m, row))
            return a.mul({a.atom("System`I"), a.call("ConstructiveDiagrams`ColorStructure", indices)});
        std::vector<Id> ordered;
        for (int rep : {-3, 3, 8}) {
            auto found = std::find(reps.begin(), reps.end(), rep);
            if (found != reps.end()) ordered.push_back(indices[found - reps.begin()]);
        }
        if (ordered.size() == 3) return a.call("ConstructiveDiagrams`ColorGenerator", std::move(ordered));
    }
    throw std::invalid_argument("ambiguous vertex color invariant: supply an explicit model color tensor");
}

void resolve_diagram_colors(std::vector<plan>& diagrams, const model& m,
                            const std::vector<std::string>& names) {
    if (std::none_of(names.begin(), names.end(), [&](const auto& n) { return m.particle(n).color != 1; }))
        return;
    std::vector<plan> output;
    for (auto& diagram : diagrams) {
        bool split = false;
        if (diagram.terms.size() > 1) {
            Algebra colors(&m.algebra());
            std::optional<Id> first;
            for (const auto& term : diagram.terms) {
                std::vector<Id> factors;
                for (std::size_t v = 0; v < term.vertices.size(); ++v)
                    factors.push_back(vertex_color(colors, m, term, v, names));
                auto tensor = colors.mul(std::move(factors));
                if (first && *first != tensor) {
                    split = true;
                    break;
                }
                first = tensor;
            }
        }
        if (split)
            for (auto& assignment : diagram.terms) {
                plan one;
                one.terms.push_back(std::move(assignment));
                output.push_back(std::move(one));
            }
        else
            output.push_back(std::move(diagram));
    }
    diagrams = std::move(output);
}

} // namespace hepcat::generation
