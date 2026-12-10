#include "ordered_shift.hpp"
#include "chart_scalar.hpp"
#include "residue.hpp"
#include "validation_inventory.hpp"
#include <algorithm>
#include <limits>
#include <numeric>
#include <random>

namespace hepcat {
namespace {
using C = validation::complex;
using R = validation::real;
using V = std::array<C, 2>;
using M = std::array<C, 4>;
using ids = std::vector<Id>;
constexpr R resolution = 128 * std::numeric_limits<R>::epsilon();
M plus(M a, const M &b) {
    for (int i = 0; i < 4; ++i)
        a[i] += b[i];
    return a;
}
M scaled(M a, C scale) {
    for (auto &x : a)
        x *= scale;
    return a;
}
M adj(const M &a) { return {a[3], -a[1], -a[2], a[0]}; }
C det(const M &a) { return a[0] * a[3] - a[1] * a[2]; }
C bilinear(const M &a, const M &b) { return a[0] * b[3] + a[3] * b[0] - a[1] * b[2] - a[2] * b[1]; }
V row(const V &u, const M &a) { return {u[0] * a[0] + u[1] * a[2], u[0] * a[1] + u[1] * a[3]}; }
V raised(const V &u) { return {u[1], -u[0]}; }
R norm(const M &a) {
    R scale = 0;
    for (auto x : a)
        scale = std::max(scale, std::abs(x));
    return scale;
}
bool finite(C x) { return std::isfinite(x.real()) && std::isfinite(x.imag()); }
M sigma(const validation::four_vector &p) {
    return {p[0] + p[3], C(p[1], -p[2]), C(p[1], p[2]), p[0] - p[3]};
}

// Form one null transverse direction per leg, then impose conservation by
// solving a four-row homogeneous system. Both spinor endpoints remain fixed.
std::vector<M> transverse(const transverse_spin_point &p, std::uint64_t seed) {
    const auto n = p.momenta.size();
    std::vector<M> q(n);
    std::vector<C> coefficients(n);
    std::mt19937_64 rng(seed);
    std::uniform_int_distribution<int> integer(1, 19);
    std::array<std::vector<C>, 4> matrix;
    for (auto &r : matrix)
        r.resize(n);
    for (std::size_t j = 0; j < n; ++j) {
        const auto u = p.angles[j], v = p.squares[j];
        q[j] = {u[0] * v[0], u[0] * v[1], u[1] * v[0], u[1] * v[1]};
        const R scale = norm(q[j]);
        if (!scale)
            throw residue_singular("zero coherent spinor in transverse shift");
        q[j] = scaled(q[j], 1 / scale);
        for (int i = 0; i < 4; ++i)
            matrix[i][j] = q[j][i];
    }
    // Choose pivot columns too: distinct physical spin states can have parallel shifts.
    std::vector<std::size_t> order(n);
    std::iota(order.begin(), order.end(), 0);
    for (int i = 0; i < 4; ++i) {
        std::size_t col = i, r = i;
        R largest = 0;
        for (std::size_t j = i; j < n; ++j)
            for (int k = i; k < 4; ++k)
                if (std::abs(matrix[k][j]) > largest) {
                    largest = std::abs(matrix[k][j]);
                    col = j;
                    r = k;
                }
        if (largest <= resolution)
            throw residue_singular("rank-deficient transverse shift");
        std::swap(matrix[i], matrix[r]);
        for (auto &x : matrix)
            std::swap(x[i], x[col]);
        std::swap(order[i], order[col]);
        const auto pivot = matrix[i][i];
        for (std::size_t j = i; j < n; ++j)
            matrix[i][j] /= pivot;
        for (int k = 0; k < 4; ++k)
            if (k != i) {
                const C factor = matrix[k][i];
                for (std::size_t j = i; j < n; ++j)
                    matrix[k][j] -= factor * matrix[i][j];
            }
    }
    for (std::size_t j = 4; j < n; ++j) {
        coefficients[order[j]] = C(integer(rng), integer(rng));
        for (int i = 0; i < 4; ++i)
            coefficients[order[i]] -= matrix[i][j] * coefficients[order[j]];
    }
    for (std::size_t j = 0; j < n; ++j) {
        if (std::abs(coefficients[j]) <= resolution)
            throw residue_singular("stationary transverse leg");
        q[j] = scaled(q[j], coefficients[j]);
    }
    return q;
}

// Extract the coefficient of the explicit simple pole. An unprotected second
// pole or an implicit singularity requires different input and is unresolved.
Id numerator(Algebra &a, Id root, Id propagator) {
    struct lead {
        long order;
        Id value;
    };
    std::map<Id, lead> cached;
    const auto one = a.integer(1), zero = a.integer(0);
    auto extract = [&](auto self, Id id) -> lead {
        if (auto it = cached.find(id); it != cached.end())
            return it->second;
        const auto n = a.node(id);
        lead out{0, id};
        if (n.head == "PropDen" && canonical_propagator(a, id) == propagator)
            out = {1, one};
        else if (n.head == "Times") {
            ids parts;
            for (Id c : n.args) {
                const auto term = self(self, c);
                out.order += term.order;
                parts.push_back(term.value);
            }
            out.value = a.mul(std::move(parts));
        } else if (n.head == "Plus") {
            std::map<long, ids> terms;
            for (Id c : n.args) {
                const auto term = self(self, c);
                terms[term.order].push_back(term.value);
            }
            auto &first = *terms.begin();
            out = {first.first, a.add(std::move(first.second))};
            if (out.value == zero && out.order < 0)
                throw residue_unsupported("unresolved cancellation of inverse channel powers");
        } else if (n.head == "Power" && n.args.size() == 2) {
            const auto base = self(self, n.args[0]);
            if (base.order) {
                mpq_class k;
                if (!a.number(n.args[1], k) || k.get_den() != 1 || abs(k) > 64)
                    throw residue_unsupported("nonintegral power of a channel propagator");
                out = {base.order * k.get_num().get_si(), a.pow(base.value, k.get_num().get_si())};
            }
        }
        return cached.emplace(id, out).first->second;
    };
    const auto term = extract(extract, root);
    if (term.order < -1)
        throw residue_unsupported("multiple pole in a sewn amplitude");
    if (term.order >= 0 && root != zero)
        throw residue_unsupported("missing explicit propagator in a signed cut");
    return term.order == -1 ? term.value : zero;
}

using momentum = std::vector<std::pair<std::size_t, C>>;
momentum read_momentum(const Algebra &a, Id id, const validation::parameters &values, std::size_t n) {
    std::map<std::size_t, C> weights;
    auto add = [&](auto self, Id x, C factor) -> void {
        const auto &node = a.node(x);
        if (node.head == "Mom" && node.args.size() == 1)
            self(self, node.args[0], factor);
        else if (node.head == "Multiparticle" || node.head == "Plus")
            for (auto k : node.args)
                self(self, k, factor);
        else if (node.head == "Times" && node.args.size() == 2)
            self(self, node.args[1], factor * validation::evaluate_scalar(a, node.args[0], values));
        else {
            int j = a.leg(x);
            if (j <= 0 || std::size_t(j) > n)
                throw residue_unsupported("invalid momentum in transverse reconstruction");
            weights[j - 1] += factor;
        }
    };
    add(add, id, 1);
    return {weights.begin(), weights.end()};
}
M sum(const momentum &terms, const std::vector<M> &momenta) {
    M total{};
    for (const auto &[leg, weight] : terms)
        total = plus(total, scaled(momenta.at(leg), weight));
    return total;
}

struct chain_endpoint {
    bool angle;
    bool reference;
    std::uint64_t index;
    V spinor(const transverse_spin_point &p) const {
        if (!reference)
            return (angle ? p.angles : p.squares).at(index);
        validation::point references;
        references.reference_seed = p.reference_seed;
        return references.reference(index, angle);
    }
};
class numerator_program {
    using operation =
        std::function<C(const transverse_spin_point &, const std::vector<M> &, const std::vector<C> &)>;
    std::vector<operation> nodes;

public:
    numerator_program(const Algebra &a, Id root, const validation::parameters &params) {
        std::map<Id, std::size_t> registers;
        auto compile = [&](auto self, Id id) -> std::size_t {
            if (auto it = registers.find(id); it != registers.end())
                return it->second;
            const auto &n = a.node(id);
            operation op;
            auto mom = [&](Id x) { return read_momentum(a, x, params, a.masses().size()); };
            if (leg_independent_scalar(a, id)) {
                const C value = validation::evaluate_scalar(a, id, params);
                op = [value](const auto &, const auto &, const auto &) { return value; };
            } else if (n.head == "Plus" || n.head == "Times") {
                std::vector<std::size_t> inputs;
                for (auto c : n.args)
                    inputs.push_back(self(self, c));
                op = [inputs = std::move(inputs), add = n.head == "Plus"](const auto &, const auto &,
                                                                          const auto &v) {
                    C value = add ? 0 : 1;
                    for (auto k : inputs)
                        if (add)
                            value += v[k];
                        else
                            value *= v[k];
                    return value;
                };
            } else if (n.head == "Power" && n.args.size() == 2) {
                mpq_class k;
                if (!a.number(n.args[1], k) || k.get_den() != 1 || abs(k) > 1024)
                    throw residue_unsupported("unsupported kinematic exponent");
                const int power = int(k.get_num().get_si());
                if (a.node(n.args[0]).head == "Mom") {
                    if (power % 2)
                        throw residue_unsupported("odd power of momentum");
                    op = [base = mom(n.args[0]), power](const auto &, const auto &p, const auto &) {
                        return std::pow(det(sum(base, p)), power / 2);
                    };
                } else {
                    auto base = self(self, n.args[0]);
                    op = [base, power](const auto &, const auto &, const auto &v) {
                        return std::pow(v[base], power);
                    };
                }
            } else if (n.head == "PropDen" && n.args.size() == 2) {
                auto mass = validation::evaluate_scalar(a, n.args[1], params);
                op = [term = mom(n.args[0]), mass](const auto &, const auto &p, const auto &) {
                    return det(sum(term, p)) - mass * mass;
                };
            } else if (n.head == "MomProd" && n.args.size() == 2) {
                op = [u = mom(n.args[0]), v = mom(n.args[1])](const auto &, const auto &p, const auto &) {
                    return bilinear(sum(u, p), sum(v, p)) / 2.L;
                };
            } else if (n.head == "Mandelstahm") {
                momentum all;
                for (auto arg : n.args) {
                    auto m = mom(arg);
                    all.insert(all.end(), m.begin(), m.end());
                }
                op = [all](const auto &, const auto &p, const auto &) { return det(sum(all, p)); };
            } else if (n.head == "SpinorChain" && n.args.size() >= 2) {
                auto endpoint = [&](Id ep) {
                    const auto &s = a.node(ep);
                    const auto size = s.args.size();
                    if (s.head == "Spinor" && (size == 3 || size == 4) &&
                        a.node(s.args[0]).head == "\"Xi\"") {
                        const auto chirality = a.node(s.args[1]).head;
                        if (chirality != "\"Angle\"" && chirality != "\"Square\"")
                            throw residue_unsupported("invalid reference chirality");
                        int leg = a.leg(s.args[2]);
                        return chain_endpoint{chirality == "\"Angle\"", true,
                                              leg > 0 ? std::uint64_t(leg)
                                                      : chart_detail::hashText(a.format(s.args[2]))};
                    }
                    if (s.head != "Spinor" || (size != 3 && size != 5) ||
                        a.node(s.args[0]).head != "\"Spin\"")
                        throw residue_unsupported("expected a coherent massive spinor: " + a.format(ep));
                    const auto type = size == 3 ? 1 : 2;
                    const auto ch = a.node(s.args[type]).head;
                    int j = a.leg(s.args[type + 1]);
                    if (size == 5) {
                        const auto &index = a.node(s.args[4]);
                        if (a.node(s.args[1]).head != "\"Upper\"" ||
                            (index.head != "VectorSpinIndex" &&
                             index.head != "ConstructiveDiagrams`VectorSpinIndex") ||
                            index.args.size() != 2 || a.leg(index.args[0]) != j ||
                            (a.leg(index.args[1]) != 1 && a.leg(index.args[1]) != 2))
                            throw residue_unsupported("expected a coherent vector spin index");
                    }
                    if (j <= 0 || std::size_t(j) > a.masses().size() ||
                        (ch != "\"Angle\"" && ch != "\"Square\""))
                        throw residue_unsupported("invalid spinor endpoint");
                    return chain_endpoint{ch == "\"Angle\"", false, std::size_t(j - 1)};
                };
                auto left = endpoint(n.args.front()), right = endpoint(n.args.back());
                if ((left.angle == right.angle) != (n.args.size() % 2 == 0))
                    throw residue_unsupported("inconsistent chirality of shifted chain");
                std::vector<momentum> insertions;
                for (auto it = n.args.begin() + 1; it != n.args.end() - 1; ++it)
                    insertions.push_back(mom(*it));
                op = [left, right, insertions = std::move(insertions)](const auto &point, const auto &p,
                                                                       const auto &) {
                    V u = left.spinor(point), v = right.spinor(point);
                    if (left.angle)
                        u = raised(u);
                    bool direct = left.angle;
                    for (const auto &term : insertions) {
                        auto m = sum(term, p);
                        u = row(u, direct ? m : adj(m));
                        direct = !direct;
                    }
                    if (!right.angle)
                        v = raised(v);
                    return u[0] * v[0] + u[1] * v[1];
                };
            } else if (n.head == "SpinorTrace") {
                if (n.args.size() % 2)
                    throw residue_unsupported("odd number of insertions in a chiral trace");
                std::vector<momentum> terms;
                for (auto x : n.args)
                    terms.push_back(mom(x));
                op = [terms = std::move(terms)](const auto &, const auto &p, const auto &) {
                    V a{1, 0}, b{0, 1};
                    bool direct = true;
                    for (const auto &term : terms) {
                        auto matrix = sum(term, p);
                        if (!direct)
                            matrix = adj(matrix);
                        a = row(a, matrix);
                        b = row(b, matrix);
                        direct = !direct;
                    }
                    return a[0] + b[1];
                };
            } else
                throw residue_unsupported("unsupported transverse spinor expression: " + n.head);
            auto index = nodes.size();
            nodes.push_back(std::move(op));
            registers.emplace(id, index);
            return index;
        };
        compile(compile, root);
    }
    C operator()(const transverse_spin_point &point, const std::vector<M> &p) const {
        std::vector<C> values;
        values.reserve(nodes.size());
        for (const auto &op : nodes)
            values.push_back(op(point, p, values));
        return values.back();
    }
};

struct channel {
    momentum partition;
    C mass;
    numerator_program coefficient;
};
} // namespace

struct ordered_shift_evaluator::program {
    std::vector<channel> cuts;
    std::vector<R> masses;
};

ordered_shift_evaluator::ordered_shift_evaluator(amplitude &process, const validation::parameters &overrides,
                                                 std::size_t workers) {
    if (!process.vertices_model_ || !process.channels_model_)
        throw residue_unsupported("transverse reconstruction requires both constructive model roles");
    const auto &model = *process.vertices_model_;
    if (model.is_feynman() || process.channels_model_->is_feynman() || process.particles().size() < 5)
        throw residue_unsupported(
            "transverse reconstruction needs a constructive vertex model and at least five legs");
    auto values = validation::model_parameters(model, overrides);
    for (const auto &[key, value] : validation::model_parameters(*process.channels_model_, overrides)) {
        auto [existing, inserted] = values.emplace(key, value);
        if (!inserted && existing->second != value)
            throw residue_unsupported("inconsistent parameter in vertex and factorization models: " + key);
    }
    auto compiled = std::make_shared<program>();
    Algebra a;
    ids masses;
    for (std::size_t i = 0; i < process.particles().size(); ++i) {
        const auto &particle = model.particle(process.particles()[i]);
        if (particle.color != 1 || particle.mass == "0" || particle.spin2 < 0 || particle.spin2 > 2)
            throw residue_unsupported("numerical transverse reconstruction currently requires massive "
                                      "color-singlet legs of spin at most one");
        const Id mass = a.parse(process.external_masses()[i]);
        masses.push_back(mass);
        auto m = validation::evaluate_scalar(a, mass, values);
        if (m.imag() != 0 || m.real() <= 0)
            throw residue_unsupported("invalid external mass for transverse shift");
        compiled->masses.push_back(m.real());
    }
    for (const auto &vertex : model.vertices())
        if (vertex.legs.size() == process.particles().size() &&
            std::is_permutation(vertex.legs.begin(), vertex.legs.end(), process.particles().begin()))
            throw residue_unsupported(
                "an independent elementary contact requires explicit boundary information");
    a.setKinematics(masses, {});
    process.generate_factorization_products(workers);
    const auto inventory = validation_detail::validation_inventory(
        a, process, amp_expression("0", process.external_masses()), false);
    for (const auto &c : inventory.channels) {
        if (!c.supplied || c.target == a.integer(0))
            continue;
        momentum legs;
        for (int j : c.shell.legs)
            legs.emplace_back(j - 1, 1);
        const Id pole = canonical_propagator(a, c.propagator);
        auto num = numerator(a, c.target, pole);
        compiled->cuts.push_back({std::move(legs),
                                  validation::evaluate_scalar(a, a.parse(c.shell.mass), values),
                                  numerator_program(a, num, values)});
    }
    compiled_ = std::move(compiled);
}

std::size_t ordered_shift_evaluator::channels() const { return compiled_->cuts.size(); }

validation::complex ordered_shift_evaluator::operator()(const validation::point &point,
                                                        std::uint64_t direction) const {
    const auto n = compiled_->masses.size();
    if (point.masses.size() != n || point.angles.size() != n || point.squares.size() != n ||
        point.momenta.size() != n)
        throw std::invalid_argument("expected one momentum, mass and pair of coherent spinors per leg");
    for (std::size_t i = 0; i < n; ++i)
        if (std::abs(point.masses[i] - compiled_->masses[i]) > resolution * compiled_->masses[i])
            throw std::invalid_argument("point and model masses differ");
    transverse_spin_point complex_point;
    complex_point.reference_seed = point.reference_seed;
    complex_point.angles = point.angles;
    complex_point.squares = point.squares;
    for (const auto &p : point.momenta)
        complex_point.momenta.push_back(sigma(p));
    return (*this)(complex_point, direction);
}
validation::complex ordered_shift_evaluator::operator()(const transverse_spin_point &point,
                                                        std::uint64_t direction) const {
    const auto n = compiled_->masses.size();
    const auto &base = point.momenta;
    if (base.size() != n || point.angles.size() != n || point.squares.size() != n)
        throw std::invalid_argument("incomplete transverse spin state");
    M total{};
    R total_scale = 0;
    for (std::size_t i = 0; i < n; ++i) {
        auto &p = base[i];
        auto scale = norm(p);
        total_scale += scale;
        total = plus(total, p);
        const auto m = compiled_->masses[i], difference = std::abs(det(p) - m * m);
        if (!std::isfinite(difference) || difference > 8 * resolution * (m * m + scale * scale))
            throw std::invalid_argument("input momentum is off shell");
        const auto &u = point.angles[i];
        const auto &v = point.squares[i];
        auto q = M{u[0] * v[0], u[0] * v[1], u[1] * v[0], u[1] * v[1]};
        if (!finite(bilinear(p, q)) || std::abs(bilinear(p, q)) > 8 * resolution * scale * norm(q))
            throw std::invalid_argument("spinors do not define a transverse momentum");
    }
    if (norm(total) > 8 * resolution * total_scale)
        throw std::invalid_argument("input momenta are not conserved");
    if (compiled_->cuts.empty())
        return {};
    const auto slope = transverse(point, direction);
    auto moved = base;
    C result = 0;
    for (const auto &cut : compiled_->cuts) {
        auto p = sum(cut.partition, base), q = sum(cut.partition, slope);
        C d0 = det(p) - cut.mass * cut.mass, d1 = bilinear(p, q), d2 = det(q);
        if (std::abs(d2) <= resolution * norm(q) * norm(q) || !std::abs(d0))
            throw residue_singular("degenerate transverse pole");
        C disc = std::sqrt(d1 * d1 - 4.L * d0 * d2);
        if (std::abs(disc) <= resolution * std::abs(d1))
            throw residue_singular("coincident transverse roots");
        // Use the larger quadratic numerator and the root product. This avoids
        // subtracting nearly equal numbers for the smaller root.
        C num1 = -d1 + disc, num2 = -d1 - disc;
        C z1 = (std::abs(num1) > std::abs(num2) ? num1 : num2) / (2.L * d2), z2 = d0 / (d2 * z1);
        auto numerator_at = [&](C z) {
            for (std::size_t i = 0; i < n; ++i)
                moved[i] = plus(base[i], scaled(slope[i], z));
            return cut.coefficient(point, moved);
        };
        const C first = numerator_at(z1), second = numerator_at(z2);
        // The residue pair is the interpolated N(0)/D(0), where N(z1) and
        // N(z2) are fixed by the independent lower amplitudes on this cut.
        result += (z1 * second - z2 * first) / ((z1 - z2) * d0);
    }
    if (!finite(result))
        throw residue_singular("nonfinite transverse reconstruction");
    return result;
}
} // namespace hepcat
