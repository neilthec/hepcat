#include "model.hpp"
#include "chart_scalar.hpp"
#include <algorithm>
#include <cstdint>
#include <set>
#include <unordered_set>

namespace hepcat {
namespace {
using chart_detail::Q;

// Unit-circle rational samples keep sqrt(1-x^2) rational for bounded input
// couplings. For dimensionful inputs, retain the order of magnitude of the
// model value. The original parameter stays symbolic in the amplitude.
Q sample_variable(const Q& value, unsigned index, unsigned variant, bool perturb) {
    if (!value) return 0;
    // Mix the two coordinates before choosing small rationals. Separate short
    // cycles in index and variant can impose identities among unrelated masses.
    std::uint64_t key = (std::uint64_t(variant) << 32) | index;
    key += 0x9e3779b97f4a7c15ULL;
    key = (key ^ (key >> 30)) * 0xbf58476d1ce4e5b9ULL;
    key = (key ^ (key >> 27)) * 0x94d049bb133111ebULL;
    key ^= key >> 31;
    const int sign = value < 0 ? -1 : 1;
    Q magnitude = abs(value);
    if (magnitude < 1) {
        Q t(1 + long(key % 19), 20 + long((key >> 16) % 13));
        t.canonicalize();
        if (perturb) t *= Q(16, 17);
        return sign * 2 * t / (1 + t * t);
    }
    const auto numerator_bits = mpz_sizeinbase(magnitude.get_num_mpz_t(), 2);
    const auto denominator_bits = mpz_sizeinbase(magnitude.get_den_mpz_t(), 2);
    mpz_class scale = mpz_class(1) << (numerator_bits - denominator_bits);
    if (magnitude < scale) scale >>= 1;
    Q sampled(sign * (7 + long(key % 23)) * scale, 8 + long((key >> 24) % 19));
    sampled.canonicalize();
    if (perturb) sampled *= Q(17, 16);
    return sampled;
}

struct definition {
    Id expression;
    unsigned variable;
};

class assignments {
    const Algebra& src;
    const std::unordered_map<Id, definition>& definitions;
    unsigned variant, perturbed_variable;
    std::set<unsigned> variables;
    Algebra numeric;
    chart_detail::Parameters scalars;
    std::unordered_map<Id, Id> memo;
    std::unordered_set<Id> active;
    Id substitute(Id id) {
        if (auto it = memo.find(id); it != memo.end()) return it->second;
        const auto& n = src.node(id);
        Id out;
        if (n.head == "ModelParameter") {
            auto it = definitions.find(id);
            if (it == definitions.end())
                throw std::invalid_argument("undeclared parameter " + src.format(id));
            if (!active.insert(id).second)
                throw std::invalid_argument("cyclic definition of " + src.format(id));
            auto d = it->second;
            Q default_value;
            if (d.variable && src.number(d.expression, default_value)) {
                if (default_value != 0) variables.insert(d.variable);
                out = numeric.exact(sample_variable(default_value, d.variable, variant, perturbed_variable == d.variable));
            } else
                out = substitute(d.expression);
            active.erase(id);
        } else if (n.compound) {
            if (n.head.rfind("System`", 0) == 0 || n.head.rfind("ConstructiveDiagrams`", 0) == 0)
                throw std::invalid_argument("unsupported exact model function " + n.head);
            std::vector<Id> args;
            for (Id child : n.args)
                args.push_back(substitute(child));
            out = numeric.call(n.head, std::move(args));
        } else
            out = numeric.atom(n.head);
        return memo.emplace(id, out).first->second;
    }

  public:
    assignments(const Algebra& a, const std::unordered_map<Id, definition>& d, unsigned v, unsigned perturbed = 0)
        : src(a), definitions(d), variant(v), perturbed_variable(perturbed), scalars(numeric, v) {}
    const std::set<unsigned>& active_variables() const { return variables; }
    std::string value(Id id) {
        auto result = scalars.value(substitute(id));
        if (!result.rational())
            throw std::invalid_argument("active model parameter is irrational on the generic sample: " +
                                        src.format(id));
        return numeric.format(numeric.exact(result.c[0]));
    }
};
model::parameter_points parameter_samples(const model& m, const std::vector<std::string>& keys,
                                         unsigned first_variant, bool probe_each_input) {
    if (keys.empty()) return {};
    const auto& arena = m.algebra();
    std::unordered_map<Id, definition> definitions;
    std::unordered_map<std::string, Id> by_name;
    auto add = [&](const model_parameter& p, unsigned variable) {
        if (!definitions.emplace(p.symbol, definition{p.definition, variable}).second)
            throw std::invalid_argument("duplicate model parameter " + p.name);
        by_name.emplace(p.name, p.symbol);
    };
    unsigned index = 0;
    for (const auto& v : m.variables())
        add(v, ++index);
    for (const auto& d : m.functions())
        add(d, 0);
    Algebra input;
    std::vector<Id> active;
    std::string scope_atom = "\"" + m.parameter_scope() + "\"";
    for (const auto& key : keys) {
        Id id = input.parse(key);
        const auto& n = input.node(id);
        if (n.head != "ModelParameter" || n.args.size() != 3)
            throw std::invalid_argument("expected a scoped model parameter");
        if (input.node(n.args[1]).head != scope_atom) continue;
        const auto& name = input.node(n.args[0]).head;
        auto i = name.size() > 1 ? by_name.find(name.substr(1, name.size() - 2)) : by_name.end();
        if (i == by_name.end() || arena.format(i->second) != input.format(id))
            throw std::invalid_argument("unknown active model parameter " + key);
        if (std::find(active.begin(), active.end(), i->second) == active.end()) active.push_back(i->second);
    }
    if (active.empty()) return {};
    model::parameter_points points;
    auto append = [&](assignments& sample) {
        auto& point = points.emplace_back();
        for (Id id : active) {
            try {
                point.emplace_back(arena.format(id), sample.value(id));
            } catch (const std::exception& e) {
                throw std::invalid_argument("supply explicit high-energy parameter points for " +
                                            arena.format(id) + ": " + e.what());
            }
        }
    };
    assignments base(arena, definitions, first_variant);
    append(base);
    if (probe_each_input) {
        for (unsigned input : base.active_variables()) {
            assignments varied(arena, definitions, first_variant, input);
            append(varied);
        }
    } else {
        for (unsigned k = 1; k < 3; ++k) {
            assignments sample(arena, definitions, first_variant + k);
            append(sample);
        }
    }
    return points;
}
} // namespace
model::parameter_points model::high_energy_parameter_points(const std::vector<std::string>& keys) const {
    return high_energy_parameter_points(keys, 1);
}
model::parameter_points model::high_energy_parameter_points(const std::vector<std::string>& keys, unsigned first_variant) const {
    return parameter_samples(*this, keys, first_variant, false);
}
model::parameter_points model::parameter_probes(const std::vector<std::string>& keys, unsigned variant) const {
    return parameter_samples(*this, keys, variant, true);
}
// Apply a model identity only if a sum of declared couplings reduces to an
// exact constant. Masses, input values and other useful abbreviations stay symbolic.
Id contract_model_couplings(Algebra &a, Id root, const model &m) {
    if (m.functions().empty())
        return root;
    std::map<Id, Id> definitions, memo;
    for (const auto &f : m.functions())
        definitions.emplace(a.parse(m.algebra().format(f.symbol)), a.parse(m.algebra().format(f.definition)));
    auto visit = [&](Id id, const auto &self) -> Id {
        if (auto it = memo.find(id); it != memo.end())
            return it->second;
        const auto &n = a.node(id);
        if (n.head != "Plus" && n.head != "Times" && n.head != "Power")
            return id;
        std::vector<Id> children;
        for (Id x : n.args)
            children.push_back(self(x, self));
        Id out = children == n.args ? id : a.call(n.head, children);
        if (n.head == "Plus") {
            std::vector<Id> expanded;
            for (Id term : children) {
                const auto &product = a.node(term);
                Id scalar = a.integer(1), symbol = term;
                if (product.head == "Times" && product.args.size() == 2) {
                    scalar = product.args[0];
                    symbol = product.args[1];
                    if (definitions.count(scalar))
                        std::swap(scalar, symbol);
                }
                mpq_class q;
                auto def = definitions.find(symbol);
                if (def == definitions.end() || !a.number(scalar, q)) {
                    expanded.clear();
                    break;
                }
                const auto &rhs = a.node(def->second);
                for (Id x : rhs.head == "Plus" ? rhs.args : std::vector<Id>{def->second})
                    expanded.push_back(a.mul({scalar, x}));
            }
            if (!expanded.empty()) {
                Id value = a.simplify(a.add(expanded));
                mpq_class q;
                if (a.number(value, q))
                    out = value;
            }
        }
        return memo.emplace(id, out).first->second;
    };
    return visit(root, visit);
}
} // namespace hepcat
