// Rational cut charts and HEPCAT's bispinor conventions. Matrices are
// complexified momenta with rational entries, so det(p) is p^2 and both
// mass shells and momentum conservation can be imposed without roundoff.
#include "chart_scalar.hpp"
#include "modular_fit.hpp"
#include "residue.hpp"

#include <algorithm>
#include <array>
#include <cctype>
#include <cstdint>
#include <cstdlib>
#include <random>
#include <set>
#include <string_view>
#include <unordered_map>

namespace hepcat {
namespace {
using namespace chart_detail;
using Legs = std::vector<int>;
using Vector = std::array<Q, 2>;
struct Matrix {
    Q a, b, c, d;
};
Q det(const Matrix& p) { return p.a * p.d - p.b * p.c; }
Matrix operator+(const Matrix& p, const Matrix& q) { return {p.a + q.a, p.b + q.b, p.c + q.c, p.d + q.d}; }
Matrix operator-(const Matrix& p, const Matrix& q) { return {p.a - q.a, p.b - q.b, p.c - q.c, p.d - q.d}; }
Matrix scale(const Q& s, const Matrix& p) { return {s * p.a, s * p.b, s * p.c, s * p.d}; }
Matrix adj(const Matrix& p) { return {p.d, -p.b, -p.c, p.a}; }
Matrix transpose(const Matrix& p) { return {p.a, p.c, p.b, p.d}; }
Matrix multiply(const Matrix& p, const Matrix& q) {
    return {p.a * q.a + p.b * q.c, p.a * q.b + p.b * q.d, p.c * q.a + p.d * q.c, p.c * q.b + p.d * q.d};
}
Vector right(const Vector& v, const Matrix& p) { return {v[0] * p.a + v[1] * p.c, v[0] * p.b + v[1] * p.d}; }
Vector left(const Matrix& p, const Vector& v) { return {p.a * v[0] + p.b * v[1], p.c * v[0] + p.d * v[1]}; }
Q inner(const Vector& p, const Vector& q) { return p[0] * q[0] + p[1] * q[1]; }
const Matrix identity{1, 0, 0, 1}, epsilon{0, 1, -1, 0};

struct Draw {
    std::mt19937_64 rng;
    int small() {
        int x = static_cast<int>(rng() % 18);
        return x < 9 ? x - 9 : x - 8;
    }
    Q ratio() {
        Q a = small(), b = small();
        return a / b;
    }
    Matrix shell(const Q& squared) {
        Q a = small(), b = small(), c = small();
        return {a, b, c, (squared + b * c) / a};
    }
};
Legs complement(const Legs& cut, std::size_t count) {
    Legs result;
    for (std::size_t i = 1; i <= count; ++i)
        if (!std::binary_search(cut.begin(), cut.end(), static_cast<int>(i)))
            result.push_back(static_cast<int>(i));
    return result;
}
std::pair<Matrix, Matrix> splitTwo(Matrix total, const Q& m1, const Q& m2, bool flip, Draw& draw) {
    Matrix r = flip ? transpose(total) : total;
    Q a = draw.small(), b = draw.small(), pivot = a * r.b - b * r.a;
    if (!r.a || !pivot) throw residue_singular("singular two-body chart pivot");
    Q k = det(r) + m1 * m1 - m2 * m2;
    Q x = (m1 * m1 * r.a - a * (k - r.d * a + r.c * b)) / pivot;
    Q y = (k - r.d * a + r.c * b + r.b * x) / r.a;
    Matrix p{a, b, x, y};
    if (flip) p = transpose(p);
    return {p, total - p};
}

class Chart {
  public:
    Legs cut, other;
    bool displaced = false;
    std::vector<Q> masses;
    std::vector<Matrix> momenta;
    std::vector<Vector> angles, squares;
    std::vector<Matrix> angleBasis, squareBasis;
    Q internalMass;
    std::uint64_t salt;
    std::array<Q, 4> projection;
    Chart(Legs legs, std::vector<Q> external, Q exchanged, std::size_t sample)
        : cut(std::move(legs)), masses(std::move(external)), internalMass(std::move(exchanged)),
          salt(mix(sample + 71)) {
        std::sort(cut.begin(), cut.end());
        if (cut.size() < 2 || cut.size() + 2 > masses.size() || cut.front() < 1 ||
            static_cast<std::size_t>(cut.back()) > masses.size() ||
            std::adjacent_find(cut.begin(), cut.end()) != cut.end())
            throw residue_unsupported("invalid physical channel subset");
        other = complement(cut, masses.size());
        if (std::make_pair(other.size(), other) < std::make_pair(cut.size(), cut)) cut.swap(other);
        std::uint64_t seed = salt;
        for (int i : cut)
            seed = mix(seed ^ static_cast<unsigned>(i));
        Draw draw{std::mt19937_64(seed)};
        std::size_t n = masses.size();
        momenta.resize(n);
        angles.resize(n);
        squares.resize(n);
        angleBasis.resize(n);
        squareBasis.resize(n);
        const Matrix total = draw.shell(internalMass * internalMass);
        bool left = sample & 1u, right = (sample >> 1) & 1u;
        if (n == 4 && internalMass == 0 &&
            std::all_of(masses.begin(), masses.end(), [](const Q& m) { return !m; }))
            right = !left;
        auto side = [&](const Legs& sideLegs, Matrix rem, bool transposed) {
            for (std::size_t j = 0; j + 2 < sideLegs.size(); ++j) {
                int i = sideLegs[j] - 1;
                momenta[i] = draw.shell(masses[i] * masses[i]);
                rem = rem - momenta[i];
            }
            int i = sideLegs[sideLegs.size() - 2] - 1, j = sideLegs.back() - 1;
            auto pair = splitTwo(rem, masses[i], masses[j], transposed, draw);
            momenta[i] = pair.first;
            momenta[j] = pair.second;
        };
        side(cut, total, left);
        side(other, scale(-1, total), right);
        Matrix check{};
        for (std::size_t i = 0; i < n; ++i) {
            const Matrix& p = momenta[i];
            const Q& m = masses[i];
            check = check + p;
            if (det(p) != m * m) throw std::logic_error("bad external shell in native cut chart");
            if (!m) {
                if (!p.a) throw residue_singular("singular external helicity frame");
                Q s = draw.ratio();
                angles[i] = {s * p.a, s * p.c};
                squares[i] = {1 / s, p.b / (p.a * s)};
            } else {
                Vector spin{Q(draw.small()), Q(draw.small())};
                angleBasis[i] = draw.shell(m);
                squareBasis[i] = scale(1 / m, multiply(epsilon, multiply(adj(p), angleBasis[i])));
                angles[i] = leftMultiply(angleBasis[i], spin);
                squares[i] = leftMultiply(squareBasis[i], spin);
            }
        }
        if (check.a || check.b || check.c || check.d || det(sum(cut)) != internalMass * internalMass)
            throw std::logic_error("bad conservation in native cut chart");
        projection = {1, draw.ratio(), draw.ratio(), draw.ratio()};
    }
    static Vector leftMultiply(const Matrix& m, const Vector& v) { return left(m, v); }
    Matrix sum(const Legs& labels) const {
        Matrix m{};
        for (int leg : labels)
            m = m + momenta.at(static_cast<std::size_t>(leg - 1));
        return m;
    }
    bool isCut(Legs legs) const {
        std::sort(legs.begin(), legs.end());
        return !displaced && (legs == cut || legs == other);
    }
    Vector reference(const std::string& kind, const std::string& label) const {
        Draw draw{std::mt19937_64(mix(hashText(kind + ":" + label) ^ salt))};
        return {draw.ratio(), draw.ratio()};
    }
};

struct PoleValue {
    // The structural power describes explicit selected propagators only.
    // Its coefficient has been restricted to the cut. Higher poles are
    // rejected: a zero leading coefficient could hide a nonzero derivative.
    int order = 0;
    Scalar coefficient;
};
struct vanishing_cut_denominator : zero_chart_denominator {
    Id base;
    explicit vanishing_cut_denominator(Id id) : base(id) {}
};
class Evaluator {
    friend class modular_tensor_row;
    const Algebra& a;
    Parameters& parameters;
    const Chart& c;
    Id cutMass;
    std::unordered_map<Id, PoleValue> values;
    std::unordered_map<Id, int> orders;
    bool prune_regular_terms = false;
    std::unordered_map<Id, Matrix> momenta;
    std::unordered_map<Id, Vector> spinors;
    std::unordered_map<Id, long> weights;
    static long addOrders(long x, long y) {
        long result;
        if (__builtin_add_overflow(x, y, &result) || result < -100000 || result > 100000)
            throw residue_unsupported("excessive pole or internal spinor weight");
        return result;
    }
    int leg(Id label) const {
        int k = a.leg(label);
        if (k <= 0 || static_cast<std::size_t>(k) > c.masses.size())
            throw residue_unsupported("unknown external leg");
        return k;
    }
    Legs legs(Id label) const {
        const auto& n = a.node(label);
        Legs out;
        if (n.head == "Multiparticle" && n.compound) {
            for (Id child : n.args)
                out.push_back(leg(child));
        } else
            out.push_back(leg(label));
        return out;
    }
    Matrix momentum(Id id) {
        if (auto found = momenta.find(id); found != momenta.end()) return found->second;
        const auto& n = a.node(id);
        Matrix p{};
        if (n.head == "Mom" && n.args.size() == 1)
            p = c.sum(legs(n.args[0]));
        else if (n.head == "Plus")
            for (Id child : n.args)
                p = p + momentum(child);
        else if (n.head == "Times" && n.args.size() == 2)
            p = scale(parameters.rational(n.args[0]), momentum(n.args[1]));
        else
            throw residue_unsupported("unsupported momentum insertion: " + n.head);
        momenta.emplace(id, p);
        return p;
    }
    std::size_t typeSlot(Id id) const {
        const auto& n = a.node(id);
        if (n.head != "Spinor" || (n.args.size() != 3 && n.args.size() != 4 && n.args.size() != 5))
            throw residue_unsupported("invalid spinor endpoint");
        return n.args.size() == 5 ? 2 : 1;
    }
    bool angle(Id id) const {
        const auto& ch = a.node(a.node(id).args[typeSlot(id)]).head;
        if (ch == "\"Angle\"") return true;
        if (ch == "\"Square\"") return false;
        throw residue_unsupported("unknown spinor chirality");
    }
    Vector cutSpinor(const Legs& components, bool isAngle) const {
        if (c.internalMass || !c.isCut(components))
            throw residue_unsupported("composite helicity spinor outside its own massless cut");
        auto p = c.sum(components);
        if (!p.a) throw residue_singular("singular composite spinor frame");
        return isAngle ? Vector{p.a, p.c} : Vector{1, p.b / p.a};
    }
    Vector spinor(Id id) {
        if (auto found = spinors.find(id); found != spinors.end()) return found->second;
        const auto& n = a.node(id);
        std::size_t t = typeSlot(id);
        const std::string& kind = a.node(n.args[0]).head;
        bool isAngle = angle(id);
        Id label = n.args[t + 1];
        Vector v{};
        if (kind == "\"Xi\"" && n.args.size() <= 4)
            v = c.reference(isAngle ? "A" : "S", a.format(label));
        else if (kind == "\"Helicity\"" && a.node(label).head == "Multiparticle" && n.args.size() <= 4)
            v = cutSpinor(legs(label), isAngle);
        else {
            int i = leg(label) - 1;
            if (kind == "\"Helicity\"" && n.args.size() <= 4 && !c.masses[i])
                v = isAngle ? c.angles[i] : c.squares[i];
            else if (kind == "\"Spin\"" && n.args.size() == 3 && c.masses[i])
                v = isAngle ? c.angles[i] : c.squares[i];
            else if (kind == "\"Spin\"" && n.args.size() == 5 && c.masses[i]) {
                bool upper = a.node(n.args[1]).head == "\"Upper\"";
                if (!upper && a.node(n.args[1]).head != "\"Lower\"")
                    throw residue_unsupported("unknown index variance");
                const auto& index = a.node(n.args[4]);
                Q projection;
                if (upper && (index.head == "VectorSpinIndex" || index.head == "ConstructiveDiagrams`VectorSpinIndex") &&
                    index.args.size() == 2 &&
                    a.leg(index.args[0]) == i + 1 && (a.leg(index.args[1]) == 1 || a.leg(index.args[1]) == 2))
                    v = isAngle ? c.angles[i] : c.squares[i];
                else if (a.number(n.args[4], projection) && (projection == Q(-1, 2) || projection == Q(1, 2))) {
                    bool first = projection < 0;
                    int sign = !upper && !first ? -1 : 1;
                    if (!upper) first = !first;
                    auto b = isAngle ? c.angleBasis[i] : c.squareBasis[i];
                    v = first ? Vector{sign * b.a, sign * b.c} : Vector{sign * b.b, sign * b.d};
                } else
                    throw residue_unsupported("uncontracted spin index");
            } else
                throw residue_unsupported("spinor metadata inconsistent with external mass");
        }
        spinors.emplace(id, v);
        return v;
    }
    static Q bracket(bool isAngle, Vector r, Vector v) {
        if (isAngle)
            r = {r[1], -r[0]};
        else
            v = {v[1], -v[0]};
        return inner(r, v);
    }
    static bool isX(const std::string& head) {
        return head == "xFactor" || head == "ConstructiveDiagrams`xFactor";
    }
    static bool isXTilde(const std::string& head) {
        return head == "xTildeFactor" || head == "ConstructiveDiagrams`xTildeFactor";
    }
    Q xFactor(Id id) const {
        const auto& n = a.node(id);
        Legs first = legs(n.args[0]);
        int j = leg(n.args[1]);
        Legs all = first;
        all.push_back(j);
        std::sort(all.begin(), all.end());
        if (c.internalMass || !c.isCut(all) || !c.masses[j - 1] ||
            det(c.sum(first)) != c.masses[j - 1] * c.masses[j - 1])
            throw residue_unsupported("x factor requires a null cut between equal-mass legs");
        bool isAngle = isX(n.head);
        // Reversing the cut momentum reverses its angle spinor and the
        // momentum-flow sign together. The ratio is independent of this choice.
        Vector r = c.reference(isAngle ? "A" : "S", "CutPhoton");
        Vector v = cutSpinor(c.cut, !isAngle);
        Q den = c.masses[j - 1] * bracket(isAngle, r, cutSpinor(c.cut, isAngle));
        if (!den) throw residue_singular("singular cut-photon x-factor reference");
        if (isAngle) {
            r = {r[1], -r[0]};
            v = {v[1], -v[0]};
        }
        Q sign = all == c.cut ? -1 : 1;
        return sign * inner(right(r, isAngle ? c.momenta[j - 1] : adj(c.momenta[j - 1])), v) / den;
    }
    Q chain(Id id) {
        const auto& w = a.node(id).args;
        if (w.size() < 2) throw residue_unsupported("empty chain");
        bool start = angle(w.front()), end = angle(w.back());
        if ((start == end) != ((w.size() - 2) % 2 == 0))
            throw residue_unsupported("inconsistent chain chirality");
        Vector row = spinor(w.front()), v = spinor(w.back());
        if (start) row = {row[1], -row[0]};
        for (std::size_t i = 1; i + 1 < w.size(); ++i) {
            auto p = momentum(w[i]);
            row = right(row, ((i % 2 == 1) == start) ? p : adj(p));
        }
        if (!end) v = {v[1], -v[0]};
        return inner(row, v);
    }
    // On a null two-leg cut, one chirality vanishes linearly and the other
    // remains regular. The exact identity <ij>[ij] = -s_ij fixes the leading
    // coefficient on either branch, including poles hidden in spinor brackets.
    PoleValue chainValue(Id id) {
        Q value = chain(id);
        if (value || c.internalMass) return {0, Scalar(value)};
        const auto& w = a.node(id).args;
        if (w.size() != 2) return {0, Scalar(value)};
        Legs pair;
        for (Id endpoint : w) {
            const auto& n = a.node(endpoint);
            if (n.args.size() != 3 || a.node(n.args[0]).head != "\"Helicity\"" ||
                a.node(n.args[2]).head == "Multiparticle")
                return {0, Scalar(value)};
            pair.push_back(leg(n.args[2]));
        }
        if (!c.isCut(pair) || pair[0] == pair[1]) return {0, Scalar(value)};
        bool isAngle = angle(w[0]);
        const auto& opposite = isAngle ? c.squares : c.angles;
        Q other = bracket(!isAngle, opposite[pair[0] - 1], opposite[pair[1] - 1]);
        if (!other) throw residue_singular("both chiralities vanish at the collinear cut");
        return {1, Scalar(-1 / other)};
    }
    PoleValue evaluate(Id id) {
        const auto& n = a.node(id);
        Q q;
        if (n.head == "NullChannelBranch" && n.args.size() == 3) {
            auto side = legs(n.args[0]);
            if (c.internalMass || side.size() != 2 || !c.isCut(side))
                throw residue_unsupported("three-point helicity branch outside its own massless cut");
            auto i = side[0]-1, j = side[1]-1;
            bool ang = a.node(n.args[1]).head == "\"Angle\"";
            const auto& frames = ang ? c.angles : c.squares;
            if (!bracket(ang, frames[i], frames[j])) return {0, Scalar{}};
            return get(n.args[2]);
        }
        if (n.head == "Plus") {
            if (prune_regular_terms) {
                const int leading = order(id);
                Scalar coefficient;
                for (Id child : n.args)
                    if (order(child) == leading)
                        coefficient += get(child).coefficient;
                return {leading, coefficient};
            }
            PoleValue best;
            bool any = false;
            for (Id child : n.args) {
                const auto& term = get(child);
                if (!any || term.order < best.order) {
                    best = term;
                    any = true;
                } else if (term.order == best.order)
                    best.coefficient += term.coefficient;
            }
            return best;
        }
        if (n.head == "Times") {
            if (n.args.empty()) return {0, Scalar(Q(1))};
            auto p = get(n.args.front());
            for (size_t i = 1; i < n.args.size(); ++i) {
                const auto& factor = get(n.args[i]);
                p.order = static_cast<int>(addOrders(p.order, factor.order));
                p.coefficient = p.coefficient * factor.coefficient;
            }
            return p;
        }
        if (n.head == "Power" && n.args.size() == 2 && a.number(n.args[1], q)) {
            const auto& base = a.node(n.args[0]);
            if (base.head == "Mom" && q.get_den() == 1 && q.get_num().fits_slong_p() &&
                q.get_num().get_si() % 2 == 0) {
                long exponent = q.get_num().get_si() / 2;
                if (base.args.size() == 1 && !c.internalMass && c.isCut(legs(base.args[0]))) {
                    if (exponent < -10000 || exponent > 10000)
                        throw residue_unsupported("unsupported Mandelstam power");
                    return {static_cast<int>(exponent), Scalar(Q(1))};
                }
                return {0, power(Scalar(det(momentum(n.args[0]))), exponent)};
            }
            if (q.get_den() == 1 && q.get_num().fits_slong_p()) {
                long k = q.get_num().get_si();
                const auto& p = get(n.args[0]);
                if (k < -100000 || k > 100000 || (p.order && std::abs(k) > 10000))
                    throw residue_unsupported("exponent outside residue budget");
                // A reference aligned with the exchanged null spinor makes its
                // gauge denominator undefined. Retry at a generic point of the
                // same branch. The internal spinor exists only on that cut.
                if (k < 0 && !p.order && p.coefficient.zero() && !c.internalMass &&
                    base.head == "SpinorChain") {
                    auto reference = [&](Id id) {
                        const auto& s = a.node(id);
                        return s.head == "Spinor" && !s.args.empty() && a.node(s.args[0]).head == "\"Xi\"";
                    };
                    auto cut_helicity = [&](Id id) {
                        const auto& s = a.node(id);
                        if (s.head != "Spinor" || s.args.empty() || a.node(s.args[0]).head != "\"Helicity\"")
                            return false;
                        const Id label = s.args.at(typeSlot(id) + 1);
                        return a.node(label).head == "Multiparticle" && c.isCut(legs(label));
                    };
                    const auto& w = base.args;
                    if (w.size() == 2 && ((reference(w[0]) && cut_helicity(w[1])) ||
                                          (reference(w[1]) && cut_helicity(w[0]))))
                        throw residue_singular("singular reference for the null exchange");
                    if (w.size() == 3 && reference(w.front()) && reference(w.back())) {
                        const auto& insertion = a.node(w[1]);
                        if (insertion.head == "Mom" && insertion.args.size() == 1 && c.isCut(legs(insertion.args[0])))
                            throw residue_singular("singular reference for the null exchange");
                    }
                }
                if (k < 0 && !p.order && p.coefficient.zero())
                    throw vanishing_cut_denominator(n.args[0]);
                long order = p.order * k;
                if (std::abs(order) > 10000) throw residue_unsupported("unsupported pole multiplicity");
                return {static_cast<int>(order), power(p.coefficient, k)};
            }
            return {0, parameters.value(id)};
        }
        if (n.head == "SpinorChain") return chainValue(id);
        if ((isX(n.head) || isXTilde(n.head)) && n.args.size() == 2) return {0, Scalar(xFactor(id))};
        if (n.head == "SpinorTrace") {
            if (n.args.size() % 2) throw residue_unsupported("odd momentum trace");
            Matrix m = identity;
            for (std::size_t i = 0; i < n.args.size(); ++i) {
                auto p = momentum(n.args[i]);
                m = multiply(m, i % 2 ? adj(p) : p);
            }
            return {0, Scalar(m.a + m.d)};
        }
        if (n.head == "MomProd" && n.args.size() == 2) {
            auto p = c.sum(legs(n.args[0])), r = c.sum(legs(n.args[1]));
            Q dot = (det(p + r) - det(p) - det(r)) / 2;
            if (!dot && a.leg(n.args[0]) && a.leg(n.args[1]) && c.isCut({leg(n.args[0]), leg(n.args[1])}))
                return {1, Scalar(Q(1, 2))}; // p_i.p_j = D_ij / 2 on this cut
            return {0, Scalar(dot)};
        }
        if (n.head == "Mandelstahm" && n.args.size() >= 2) {
            Legs all;
            for (Id label : n.args) {
                auto list = legs(label);
                all.insert(all.end(), list.begin(), list.end());
            }
            if (!c.internalMass && c.isCut(all)) return {1, Scalar(Q(1))};
            return {0, Scalar(det(c.sum(all)))};
        }
        if (n.head == "Mass" && n.args.size() == 1) return {0, Scalar(c.masses[leg(n.args[0]) - 1])};
        if (n.head == "PropDen" && n.args.size() == 2 && a.node(n.args[0]).head == "Mom" &&
            a.node(n.args[0]).args.size() == 1) {
            Legs label = legs(a.node(n.args[0]).args[0]);
            if (c.isCut(label) && n.args[1] == cutMass) return {1, Scalar(Q(1))};
            Q m = parameters.rational(n.args[1]);
            return {0, Scalar(det(c.sum(label)) - m * m)};
        }
        return {0, parameters.value(id)};
    }

  public:
    Evaluator(const Algebra& arena, Parameters& par, const Chart& chart, Id mass)
        : a(arena), parameters(par), c(chart), cutMass(mass) {}
    void prune_large_sums(bool enabled) { prune_regular_terms = enabled; }
    // The existing Laurent rules choose the lowest structural order even
    // when its coefficient vanishes. Determine that same order without
    // multiplying every regular subtree on a large physical cut. Reciprocals
    // and primitives still evaluate on the chart, preserving singular retries
    // and errors for unsupported factors.
    int order(Id id) {
        if (auto it = values.find(id); it != values.end())
            return it->second.order;
        if (auto it = orders.find(id); it != orders.end())
            return it->second;
        const auto &n = a.node(id);
        if (n.head != "Times" && n.head != "Plus")
            return get(id).order;
        int result = 0;
        if (n.head == "Times") {
            for (Id f : n.args)
                result = static_cast<int>(addOrders(result, order(f)));
        } else if (!n.args.empty()) {
            result = order(n.args.front());
            for (Id f : n.args)
                result = std::min(result, order(f));
        }
        orders.emplace(id, result);
        return result;
    }
    long internalWeight(Id id) {
        if (auto it = weights.find(id); it != weights.end()) return it->second;
        const auto& n = a.node(id);
        long weight = 0;
        if (n.head == "NullChannelBranch" && n.args.size() == 3)
            weight = internalWeight(n.args[2]);
        else if (isX(n.head))
            weight = -2;
        else if (isXTilde(n.head))
            weight = 2;
        else if (n.head == "Spinor" && n.args.size() >= 3 && a.node(n.args[0]).head == "\"Helicity\"" &&
                 a.node(n.args[2]).head == "Multiparticle")
            weight = angle(id) ? 1 : -1;
        else if (n.head == "Power" && n.args.size() == 2) {
            long base = internalWeight(n.args[0]);
            Q exponent;
            if (base) {
                if (!a.number(n.args[1], exponent) || exponent.get_den() != 1 || abs(exponent) > 10000)
                    throw residue_unsupported("nonintegral internal helicity weight");
                weight = addOrders(0, base * exponent.get_num().get_si());
            }
        } else if (n.head == "Plus") {
            if (!n.args.empty()) weight = internalWeight(n.args.front());
            for (Id child : n.args)
                if (internalWeight(child) != weight)
                    throw residue_unsupported("inhomogeneous sewn internal helicity weights");
        } else if (n.head == "Times" || n.head == "SpinorChain") {
            for (Id child : n.args)
                weight = addOrders(weight, internalWeight(child));
        }
        weights.emplace(id, weight);
        return weight;
    }
    const PoleValue& get(Id id) {
        if (auto found = values.find(id); found != values.end()) return found->second;
        return values.emplace(id, evaluate(id)).first->second;
    }
};
// A single spurious extra power of the cut propagator can cancel between
// diagrams. Evaluate its constant and linear numerator coefficients exactly
// on a deformation that keeps all external momenta on shell. The parameter
// is the selected inverse propagator itself, fixing the residue normalization.
class double_cut_limit {
  struct dual {
    int order;
    Scalar value, slope;
  };
  const Algebra &a;
  Chart center;
  Parameters &parameters;
  Id cut_mass;
  Q jacobian;
  int l = -1, r = -1;
  Matrix transfer;
  std::vector<Chart> frames;
  std::vector<std::unique_ptr<Evaluator>> evaluators;
  std::unordered_map<Id, dual> cache;

  dual multiply(const dual &x, const dual &y) {
    return {x.order + y.order, x.value * y.value,
            x.value * y.slope + x.slope * y.value};
  }
  dual raised(const dual &x, long k) {
    if (k == 0)
      return {0, Scalar(Q(1)), {}};
    return {static_cast<int>(x.order * k), power(x.value, k),
            x.slope * Scalar(Q(k)) * power(x.value, k == 1 ? 0 : k - 1)};
  }
  dual add(const dual &x, const dual &y) {
    if (x.order > y.order)
      return add(y, x);
    if (x.order == y.order)
      return {x.order, x.value + y.value, x.slope + y.slope};
    return {x.order, x.value,
            x.order + 1 == y.order ? x.slope + y.value : x.slope};
  }
  // Chain and trace entries are polynomials: each external spinor and
  // each matrix is at most linear in this particular deformation.
  dual primitive(Id id) {
    const auto &n = a.node(id);
    auto base = evaluators.front()->get(id).coefficient;
    int degree = 0;
    if (n.head == "SpinorChain" || n.head == "SpinorTrace")
      degree = static_cast<int>(n.args.size());
    else if (n.head == "PropDen" || n.head == "Mandelstahm" ||
             n.head == "MomProd")
      degree = 2;
    else if (n.head == "Power" && n.args.size() == 2 &&
             a.node(n.args[0]).head == "Mom") {
      Q exponent;
      if (!a.number(n.args[1], exponent) || exponent != 2)
        throw residue_unsupported(
            "unsupported momentum power in a double-pole derivative");
      degree = 2;
    } else if (n.head == "xFactor" || n.head == "xTildeFactor" ||
               n.head == "ConstructiveDiagrams`xFactor" ||
               n.head == "ConstructiveDiagrams`xTildeFactor")
      throw residue_unsupported(
          "internal helicity factor has no chosen continuation off this cut");
    if (!degree)
      return {0, base, {}};
    if (degree > static_cast<int>(frames.size()) - 1)
      throw residue_unsupported("spinor chain exceeds cut-derivative bound");
    Scalar slope;
    // Newton forward differences, using f'(0) = sum (-1)^(k-1) Delta^k f(0)/k.
    std::vector<Scalar> differences{base};
    for (int j = 1; j <= degree; ++j)
      differences.push_back(evaluators[j]->get(id).coefficient);
    for (int k = 1; k <= degree; ++k) {
      for (int j = 0; j < degree + 1 - k; ++j)
        differences[j] = differences[j + 1] + differences[j] * Scalar(Q(-1));
      slope = slope + differences.front() * Scalar(Q(k % 2 ? 1 : -1, k));
    }
    return {0, base, slope};
  }
  dual visit(Id id) {
    if (auto f = cache.find(id); f != cache.end())
      return f->second;
    const auto &n = a.node(id);
    dual v{0, Scalar(Q(1)), {}};
    if (n.head == "Times") {
      for (auto child : n.args)
        v = multiply(v, visit(child));
    } else if (n.head == "Plus" && !n.args.empty()) {
      v = visit(n.args.front());
      for (std::size_t i = 1; i < n.args.size(); ++i)
        v = add(v, visit(n.args[i]));
    } else if (n.head == "Power" && n.args.size() == 2) {
      Q e;
      if (a.number(n.args[1], e) && e.get_den() == 1 && abs(e) < 10000 &&
          a.node(n.args[0]).head != "Mom")
        v = raised(visit(n.args[0]), e.get_num().get_si());
      else
        v = primitive(id);
    } else if (n.head == "PropDen" && n.args.size() == 2 &&
               n.args[1] == cut_mass && a.node(n.args[0]).head == "Mom") {
      const auto &label = a.node(a.node(n.args[0]).args.at(0));
      std::vector<int> legs;
      for (auto i : label.args)
        legs.push_back(a.leg(i));
      v = label.head == "Multiparticle" && center.isCut(legs)
              ? dual{1, Scalar(Q(1)), {}}
              : primitive(id);
    } else
      v = primitive(id);
    cache.emplace(id, v);
    return v;
  }

public:
  double_cut_limit(const Algebra &a_, Parameters &params, const Chart &chart, Id mass, std::size_t max_degree,
                   bool alternate = false, int series_terms = 8)
      : a(a_), center(chart), parameters(params), cut_mass(mass), reserve_order(series_terms) {
      auto k = center.sum(center.cut);
      for (int i : center.cut)
          for (int j : center.other) {
              if (alternate || l >= 0 || center.masses[i - 1] || center.masses[j - 1]) continue;
              for (bool reverse : {false, true}) {
                  int x = (reverse ? j : i) - 1, y = (reverse ? i : j) - 1;
                  auto u = center.angles[y], v = center.squares[x];
                  Matrix q{u[0] * v[0], u[0] * v[1], u[1] * v[0], u[1] * v[1]};
                  Q delta = det(k + (reverse ? scale(-1, q) : q)) - det(k);
                  if (delta) {
                      l = x;
                      r = y;
                      transfer = q;
                      jacobian = delta;
                      break;
                  }
              }
          }
      // A two-null-leg shift can be tangent to the selected channel or
      // lack a massless leg on one side. Three rank-one deformations with
      // the same angle spinor u also preserve every external determinant.
      // For massive p, v.adj(p).u = 0 fixes the square spinor direction v.
      // Schouten gives weights w_i such that sum_i w_i v_i = 0.
      struct motion {
          size_t leg;
          Q weight;
          Matrix step;
      };
      std::vector<motion> motions;
      Vector shared{};
      bool square_shift = false;
      if (l < 0) {
          auto bracket = [](const Vector &x, const Vector &y) -> Q { return x[0] * y[1] - x[1] * y[0]; };
          const std::array<Vector, 3> directions = alternate
                                                       ? std::array<Vector, 3>{{{3, 2}, {1, -4}, {2, 1}}}
                                                       : std::array<Vector, 3>{{{1, 2}, {2, -1}, {1, 3}}};
          for (bool transpose_shift : {alternate, !alternate}) {
              for (const Vector &u : directions) {
                  std::vector<Vector> v = transpose_shift ? center.angles : center.squares;
                  for (size_t i = 0; i < v.size(); ++i)
                      if (center.masses[i]) {
                          auto p = transpose_shift ? transpose(center.momenta[i]) : center.momenta[i];
                          auto normal = left(adj(p), u);
                          v[i] = {normal[1], -normal[0]};
                      }
                  for (size_t i = 0; !jacobian && i < v.size(); ++i)
                      for (size_t j = i + 1; !jacobian && j < v.size(); ++j)
                          for (size_t h = j + 1; !jacobian && h < v.size(); ++h) {
                              std::array<size_t, 3> legs{i, j, h};
                              std::vector<motion> trial;
                              Matrix channel_step{};
                              for (size_t n = 0; n < 3; ++n) {
                                  auto k = legs[n];
                                  Q w = bracket(v[legs[(n + 1) % 3]], v[legs[(n + 2) % 3]]);
                                  Matrix step = scale(
                                      w, {u[0] * v[k][0], u[0] * v[k][1], u[1] * v[k][0], u[1] * v[k][1]});
                                  if (transpose_shift) step = transpose(step);
                                  trial.push_back({k, w, step});
                                  if (std::binary_search(center.cut.begin(), center.cut.end(), int(k + 1)))
                                      channel_step = channel_step + step;
                              }
                              jacobian = det(k + channel_step) - det(k);
                              if (jacobian) {
                                  motions = std::move(trial);
                                  shared = u;
                                  square_shift = transpose_shift;
                              }
                          }
                  if (jacobian) break;
              }
              if (jacobian) break;
          }
          if (!jacobian) throw residue_singular("cut chart has no transverse spinor deformation");
      }
      frames.reserve(max_degree + 1);
      for (std::size_t t = 0; t <= max_degree; ++t) {
          frames.push_back(center);
          auto &f = frames.back();
          f.displaced = true;
          Q z = Q(t) / jacobian;
          if (motions.empty()) {
              f.momenta[l] = f.momenta[l] + scale(z, transfer);
              f.momenta[r] = f.momenta[r] - scale(z, transfer);
              for (int k = 0; k < 2; ++k) {
                  f.angles[l][k] += z * center.angles[r][k];
                  f.squares[r][k] -= z * center.squares[l][k];
              }
          } else {
              for (const auto &move : motions) {
                  const auto i = move.leg;
                  f.momenta[i] = center.momenta[i] + scale(z, move.step);
                  if (!f.masses[i]) {
                      auto &spinor = square_shift ? f.squares[i] : f.angles[i];
                      for (size_t c = 0; c < 2; ++c)
                          spinor[c] += z * move.weight * shared[c];
                  } else {
                      // Hold the massive angle basis and its little-group state fixed.
                      // The corresponding square basis is linear in the adjugate.
                      auto transport = scale(1 / f.masses[i], ::hepcat::multiply(epsilon, adj(f.momenta[i])));
                      f.squareBasis[i] = ::hepcat::multiply(transport, center.angleBasis[i]);
                      f.squares[i] = left(transport, center.angles[i]);
                  }
              }
          }
          evaluators.push_back(std::make_unique<Evaluator>(a, parameters, f, cut_mass));
      }
  }
  // A certificate of the known part of a Laurent series in D=P_cut^2-m^2.
  // exact means that every coefficient above the stored interval is zero.
  struct series {
      int start = 0;
      std::vector<Scalar> c;
      bool exact = true;
      bool zero() const { return exact && c.empty(); }
      int end() const { return start + int(c.size()); }
      Scalar at(int k) const { return k >= start && k < end() ? c[k - start] : Scalar{}; }
      void normalize() {
          size_t i = 0;
          while (i < c.size() && c[i].zero())
              ++i;
          start += int(i);
          c.erase(c.begin(), c.begin() + i);
          if (exact) {
              while (!c.empty() && c.back().zero())
                  c.pop_back();
              if (c.empty()) start = 0;
          }
      }
  };
  // Unknown tails are tracked explicitly. Exhaustion cannot certify a residue.
  const int reserve_order;
  std::unordered_map<Id, series> coefficients;
  series combine(const series &x, const series &y, bool product) {
      if (x.zero()) return product ? x : y;
      if (y.zero()) return product ? y : x;
      series out;
      if (std::abs(x.start) > 100000 || std::abs(y.start) > 100000)
          throw residue_unsupported("cut series order exceeds exact chart budget");
      out.start = product ? x.start + y.start : std::min(x.start, y.start);
      const int maxend = out.start + reserve_order;
      int end;
      if (product) {
          end = x.exact && y.exact ? x.end() + y.end() - 1 : maxend;
          if (!x.exact) end = std::min(end, x.end() + y.start);
          if (!y.exact) end = std::min(end, y.end() + x.start);
      } else {
          end = x.exact && y.exact ? std::max(x.end(), y.end()) : maxend;
          if (!x.exact) end = std::min(end, x.end());
          if (!y.exact) end = std::min(end, y.end());
      }
      out.exact = x.exact && y.exact && end <= maxend;
      end = std::min(maxend, end);
      for (int k = out.start; k < end; ++k) {
          Scalar value;
          if (product) {
              for (int j = x.start; j < x.end() && j <= k - y.start; ++j)
                  value = value + x.at(j) * y.at(k - j);
          } else
              value = x.at(k) + y.at(k);
          out.c.push_back(value);
      }
      out.normalize();
      return out;
  }
  series reciprocal(const series &x) {
      if (x.c.empty()) throw residue_singular("vanishing denominator on transverse cut chart");
      series out{-x.start, {inverse(x.c.front())}, x.exact && x.c.size() == 1};
      size_t n = out.exact ? 1 : (x.exact ? reserve_order : std::min<size_t>(reserve_order, x.c.size()));
      while (out.c.size() < n) {
          auto k = out.c.size();
          Scalar total;
          for (size_t j = 1; j <= k && j < x.c.size(); ++j)
              total = total + x.c[j] * out.c[k - j];
          out.c.push_back(total * Scalar(Q(-1)) * out.c.front());
      }
      return out;
  }
  series primitive_series(Id id) {
      const auto &n = a.node(id);
      int degree = 0;
      if (n.head == "SpinorChain" || n.head == "SpinorTrace") {
          degree = int(n.args.size());
          for (Id child : n.args) {
              const auto &z = a.node(child);
              if (z.head == "Spinor" && z.args.size() >= 3 && a.node(z.args[0]).head == "\"Helicity\"")
                  if (a.node(z.args[2]).head == "Multiparticle")
                      throw residue_unsupported("internal helicity spinor has no off-cut continuation");
          }
      } else if (n.head == "PropDen" || n.head == "MomProd" || n.head == "Mandelstahm" ||
                 (n.head == "Power" && a.node(n.args[0]).head == "Mom"))
          degree = 2;
      else if (n.compound && n.head != "ModelParameter" && n.head != "Rational" &&
               n.head != "System`Complex" && n.head != "Power")
          throw residue_unsupported("on-shell-only or unsupported primitive in cut series");
      if (n.head == "Power") {
          Q exponent;
          if (!a.number(n.args[1], exponent)) throw residue_unsupported("nonconstant cut-series exponent");
          if (a.node(n.args[0]).head == "Mom" && exponent != 2)
              throw residue_unsupported("unsupported momentum power in cut series");
      }
      if (degree >= int(evaluators.size())) throw residue_unsupported("primitive too large for cut series");
      // Interpolate in the inverse propagator itself. The polynomial degree bound
      // follows because every external spinor and every momentum is affine.
      std::vector<Scalar> differences;
      for (int t = 0; t <= degree; ++t)
          differences.push_back(evaluators[t]->get(id).coefficient);
      std::vector<Q> basis{1};
      series out{0, std::vector<Scalar>(degree + 1), true};
      for (int i = 0; i <= degree; ++i) {
          for (size_t j = 0; j < basis.size(); ++j)
              out.c[j] = out.c[j] + differences[0] * Scalar(basis[j]);
          for (int j = 0; j < degree - i; ++j)
              differences[j] = differences[j + 1] + differences[j] * Scalar(Q(-1));
          std::vector<Q> next(basis.size() + 1);
          for (size_t j = 0; j < basis.size(); ++j) {
              next[j] -= basis[j] * i / (i + 1);
              next[j + 1] += basis[j] / (i + 1);
          }
          basis = std::move(next);
      }
      out.normalize();
      return out;
  }
  template<class Check>
  series expand(Id id, const Check& check) {
      if (auto it = coefficients.find(id); it != coefficients.end()) return it->second;
      const auto &n = a.node(id);
      series out;
      if (n.head == "Times" || n.head == "Plus") {
          bool product = n.head == "Times";
          if (product) out.c.push_back(Scalar(Q(1)));
          for (Id child : n.args)
              out = combine(out, expand(child, check), product);
      } else if (n.head == "Power" && n.args.size() == 2 && a.node(n.args[0]).head != "Mom") {
          Q k;
          if (a.number(n.args[1], k) && k.get_den() == 1 && abs(k) <= 1024) {
              long exponent = k.get_num().get_si();
              auto base = expand(n.args[0], check);
              if (exponent < 0) {
                  // The initial on-cut evaluation stopped at the first zero.
                  // Other implicit divisors can intersect that pole only here.
                  if (base.start > 0 && a.node(n.args[0]).head != "PropDen")
                      check(n.args[0]);
                  base = reciprocal(base);
                  exponent = -exponent;
              }
              out.c.push_back(Scalar(Q(1)));
              while (exponent) {
                  if (exponent & 1) out = combine(out, base, true);
                  exponent /= 2;
                  if (exponent) base = combine(base, base, true);
              }
          } else if (a.node(n.args[0]).compound && a.node(n.args[0]).head != "ModelParameter")
              throw residue_unsupported("nonintegral kinematic power in cut series");
          else
              out = primitive_series(id);
      } else
          out = primitive_series(id);
      return coefficients[id] = out;
  }

public:
  template<class Check>
  Scalar laurent_residue(Id id, const Check& check) {
      const auto value = expand(id, check);
      if (value.zero() || value.start >= 0) return {};
      if (value.c.empty() || value.start < -1)
          throw residue_unsupported("higher-order pole or insufficient cut series");
      return value.c.front();
  }

  Scalar residue(Id root) {
    auto v = visit(root);
    if (v.order < -2 || (v.order == -2 && !v.value.zero()))
      throw residue_unsupported(
          "uncancelled or unresolved higher-order physical pole");
    return v.order == -2 ? v.slope : (v.order == -1 ? v.value : Scalar{});
  }
};

template <class F>
auto sample_cut(const Algebra& algebra, const numerator_shell& channel, const std::vector<Id>& expressions,
                std::size_t sample, const std::map<Id, Q>& parameter_values, F project) {
    Algebra local(&algebra);
    Id mass = local.parse(channel.mass);
    Parameters params(local, sample, parameter_values);
    std::vector<Q> masses;
    for (Id id : algebra.masses())
        masses.push_back(params.rational(id));
    Chart chart(channel.legs, std::move(masses), params.rational(mass), sample);
    bool checked_intersections = false;
    std::set<Id> checked_denominators;
    // Both transverse deformations can stay on an accidental second
    // divisor, giving the same incorrect simple residue. A nonzero
    // witness on this branch separates it from an implicit cut pole.
    // Keep the masses and couplings fixed and share the witness test
    // across color projections at this point.
    auto check_denominator = [&](Id base) {
        if (checked_denominators.count(base)) return;
        for (unsigned retry = 1, regular = 0; retry <= 64 && regular < 3; ++retry) {
            bool separate;
            try {
                Chart sibling(chart.cut, chart.masses, chart.internalMass, sample + 4 * retry);
                Evaluator probe(local, params, sibling, mass);
                const auto& v = probe.get(base);
                ++regular;
                separate = v.order == 0 && !v.coefficient.zero();
            } catch (const residue_singular&) {
                continue;
            }
            if (separate)
                throw residue_singular("additional denominator vanishes at this cut sample");
        }
        checked_denominators.insert(base);
    };
    using limit_type = std::optional<double_cut_limit>;
    auto measure = [&](Id id, Evaluator& evaluator, limit_type& limit, limit_type& second) -> Scalar {
        if (evaluator.internalWeight(id) != 0)
            throw residue_unsupported("unbalanced sewn internal helicity weight");
        try {
            evaluator.prune_large_sums(algebra.cost(id) > 4096);
            // A regular sum has zero residue. order() still evaluates all
            // reciprocals and can request a Laurent limit for a hidden pole.
            if (algebra.cost(id) > 4096 && evaluator.order(id) >= 0) return Scalar{};
            const auto &p = evaluator.get(id);
            if (p.order < -1) {
                if (!p.coefficient.zero())
                    throw residue_unsupported("uncancelled higher-order physical pole");
                if (p.order < -2) {
                    if (p.order < -24)
                        throw residue_unsupported("physical-pole multiplicity exceeds the exact cut-series budget");
                    const int terms = 2 - p.order;
                    // Resolve apparent extra powers in the displayed formula. A
                    // genuine higher pole or an unknown Laurent tail must fail.
                    const auto residue = double_cut_limit(local, params, chart, mass, 16, false, terms)
                        .laurent_residue(id, check_denominator);
                    double_cut_limit alternate(local, params, chart, mass, 16, true, terms);
                    if (residue.c != alternate.laurent_residue(id, check_denominator).c)
                        throw residue_singular("path-dependent cut limit");
                    return residue;
                }
                if (!limit) limit.emplace(local, params, chart, mass, 16);
                return limit->residue(id);
            } else
                return p.order == -1 ? p.coefficient : Scalar{};
        } catch (const zero_chart_denominator &error) {
            // A residue in one channel is defined at a generic point of that
            // divisor. A second propagator on shell contaminates this limit.
            if (!checked_intersections) {
                std::set<Id> visited;
                auto check = [&](auto self, Id x) -> void {
                    if (!visited.insert(x).second) return;
                    const auto &n = local.node(x);
                    if (n.head == "PropDen") {
                        const auto &d = evaluator.get(x);
                        if (d.order == 0 && d.coefficient.zero())
                            throw residue_singular("coincident physical cuts");
                    } else
                        for (Id child : n.args)
                            self(self, child);
                };
                for (Id root : expressions)
                    check(check, root);
                checked_intersections = true;
            }
            if (const auto* zero = dynamic_cast<const vanishing_cut_denominator*>(&error))
                check_denominator(zero->base);
            if (!limit) limit.emplace(local, params, chart, mass, 16);
            if (!second) second.emplace(local, params, chart, mass, 16, true);
            auto first = limit->laurent_residue(id, check_denominator);
            if (first.c != second->laurent_residue(id, check_denominator).c)
                throw residue_singular("path-dependent cut limit");
            return first;
        }
    };
    Evaluator shared(local, params, chart, mass);
    limit_type limit, second;
    std::vector<decltype(project(chart, Scalar{}))> row;
    row.reserve(expressions.size());
    for (Id id : expressions) {
        const auto& sum = algebra.node(id);
        if (algebra.cost(id) > 10000000 && sum.head == "Plus" && sum.args.size() >= 8) {
            // Linearity is enough when every summand has a well-defined residue
            // and no higher pole. Release its chart cache before the next term.
            // If higher poles or path dependence cancel only across terms, apply
            // the original Laurent test to the full sum at the same point.
            try {
                Scalar coefficient;
                for (Id term : sum.args) {
                    Evaluator part(local, params, chart, mass);
                    limit_type first_path, second_path;
                    coefficient += measure(term, part, first_path, second_path);
                }
                row.push_back(project(chart, coefficient));
                continue;
            } catch (const residue_unsupported&) {
            } catch (const residue_singular&) {
            }
        }
        row.push_back(project(chart, measure(id, shared, limit, second)));
    }
    return row;
}
// Modular rows only propose coefficients. Evaluate the shared spinor/propagator
// primitives on the same exact charts as the characteristic-zero control, then
// compose their many distinct tensor products directly modulo the fitting prime.
class modular_tensor_row {
    using field = fit_detail::modular_system;
    using word = field::word;
    struct value {
        int order;
        std::array<word, 4> c;
    };
    const Algebra &a;
    Evaluator &evaluator;
    std::unordered_map<Id, value> cache;
    std::array<word, 4> projection;
    static word add(word a, word b) { return a + b >= field::prime ? a + b - field::prime : a + b; }
    using vector = std::array<word, 2>;
    using matrix = std::array<word, 4>;
    std::unordered_map<Id, vector> spinors;
    std::unordered_map<Id, matrix> momenta;

    vector spinor(Id id) {
        if (auto it = spinors.find(id); it != spinors.end()) return it->second;
        const auto v = evaluator.spinor(id);
        return spinors.emplace(id, vector{field::field(v[0]), field::field(v[1])}).first->second;
    }
    matrix momentum(Id id) {
        if (auto it = momenta.find(id); it != momenta.end()) return it->second;
        const auto p = evaluator.momentum(id);
        return momenta.emplace(id, matrix{field::field(p.a), field::field(p.b),
                                          field::field(p.c), field::field(p.d)}).first->second;
    }
    static word negative(word x) { return x ? field::prime - x : 0; }
    static word inner(word a, word b, word c, word d) {
        return add(field::product(a, b), field::product(c, d));
    }
    word chain(const std::vector<Id>& w) {
        if (w.size() < 2) throw residue_unsupported("empty chain");
        const bool start = evaluator.angle(w.front()), end = evaluator.angle(w.back());
        if ((start == end) != ((w.size() - 2) % 2 == 0))
            throw residue_unsupported("inconsistent chain chirality");
        auto row = spinor(w.front()), column = spinor(w.back());
        if (start) row = {row[1], negative(row[0])};
        for (std::size_t i = 1; i + 1 < w.size(); ++i) {
            auto p = momentum(w[i]);
            if ((i % 2 == 1) != start) p = {p[3], negative(p[1]), negative(p[2]), p[0]};
            row = {inner(row[0], p[0], row[1], p[2]), inner(row[0], p[1], row[1], p[3])};
        }
        if (!end) column = {column[1], negative(column[0])};
        return inner(row[0], column[0], row[1], column[1]);
    }
    value get(Id id) {
        if (auto hit = cache.find(id); hit != cache.end()) return hit->second;
        value result{0, {}};
        const auto &n = a.node(id);
        if (n.head == "SpinorChain") {
            const auto coefficient = chain(n.args);
            // A bracket can vanish linearly on a collinear cut. Its leading
            // coefficient and order then come from the exact residue chart.
            if (coefficient || n.args.size() != 2) {
                result.c[0] = coefficient;
                cache.emplace(id, result);
                return result;
            }
        }
        if (n.head == "Times") {
            result.c[0] = 1;
            for (Id child : n.args) {
                const auto x = get(child);
                if ((long)result.order + x.order > 100000 || (long)result.order + x.order < -100000)
                    throw residue_unsupported("excessive modular pole order");
                result.order += x.order;
                std::array<word, 4> next{};
                for (unsigned i = 0; i < 4; ++i)
                    if (result.c[i])
                        for (unsigned j = 0; j < 4; ++j)
                            if (x.c[j]) {
                                auto v = field::product(result.c[i], x.c[j]);
                                if (i & j & 1) v = add(v, v);
                                if ((i & j & 2) && v) v = field::prime - v;
                                next[i ^ j] = add(next[i ^ j], v);
                            }
                result.c = next;
            }
        } else if (n.head == "Plus" && !n.args.empty()) {
            result = get(n.args.front());
            for (std::size_t i = 1; i < n.args.size(); ++i) {
                const auto x = get(n.args[i]);
                if (x.order < result.order) result = x;
                else if (x.order == result.order)
                    for (unsigned j = 0; j < 4; ++j) result.c[j] = add(result.c[j], x.c[j]);
            }
        } else {
            const auto &x = evaluator.get(id);
            result.order = x.order;
            for (unsigned i = 0; i < 4; ++i)
                result.c[i] = field::field(x.coefficient.c[i]);
        }
        cache.emplace(id, result);
        return result;
    }

  public:
    modular_tensor_row(const Algebra &algebra, Evaluator &eval, const Chart &chart)
        : a(algebra), evaluator(eval) {
        for (unsigned i = 0; i < 4; ++i)
            projection[i] = field::field(chart.projection[i]);
    }
    word residue(Id root) {
        if (evaluator.internalWeight(root) != 0)
            throw residue_unsupported("unbalanced sewn internal helicity weight");
        const auto x = get(root);
        if (x.order < -1) throw residue_unsupported("modular row requires a simple pole");
        if (x.order > -1) return 0;
        word result = 0;
        for (unsigned i = 0; i < 4; ++i)
            result = add(result, field::product(projection[i], x.c[i]));
        return result;
    }
};
} // namespace

std::vector<mpq_class> residue_sample(const Algebra& a, const numerator_shell& cut,
                                      const std::vector<Id>& expressions, std::size_t sample,
                                      const std::map<Id, mpq_class>& parameters) {
    return sample_cut(a, cut, expressions, sample, parameters, [](const Chart& chart, const Scalar& s) {
        Q result = 0;
        for (unsigned j = 0; j < 4; ++j)
            result += chart.projection[j] * s.c[j];
        return result;
    });
}
std::vector<mpq_class> residue_sample(const Algebra& a, const numerator_shell& cut, const std::vector<Id>& expressions, std::size_t sample) {
    return residue_sample(a, cut, expressions, sample, {});
}
std::vector<std::uint32_t> modular_residue_sample(const Algebra &a, const numerator_shell &channel,
                                                  const std::vector<Id> &expressions, std::size_t sample,
                                                  const std::map<Id, mpq_class> &parameter_values) {
    using field = fit_detail::modular_system;
    Algebra local(&a);
    const Id mass = local.parse(channel.mass);
    Parameters parameters(local, sample, parameter_values);
    std::vector<Q> masses;
    for (Id m : a.masses())
        masses.push_back(parameters.rational(m));
    Chart chart(channel.legs, std::move(masses), parameters.rational(mass), sample);
    Evaluator evaluator(local, parameters, chart, mass);
    modular_tensor_row tensor(local, evaluator, chart);
    std::vector<field::word> row;
    row.reserve(expressions.size());
    // The target and seed contain general sums. Their exact limit handles hidden
    // denominators. The wide remainder of the row consists of local tensors.
    try {
        for (Id root : expressions)
            row.push_back(tensor.residue(root));
        return row;
    } catch (const zero_chart_denominator &) {
    } catch (const residue_unsupported &) {
    }
    // The exact fallback must see the entire row to detect intersecting cuts.
    row.clear();
    for (const auto &x : residue_sample(a, channel, expressions, sample, parameter_values))
        row.push_back(field::field(x));
    return row;
}

std::vector<std::array<mpq_class, 4>> residue_components(const Algebra& a, const numerator_shell& cut,
                                                         const std::vector<Id>& expressions,
                                                         std::size_t sample,
                                                         const std::map<Id, mpq_class>& parameters) {
    return sample_cut(a, cut, expressions, sample, parameters,
                      [](const Chart&, const Scalar& s) { return s.c; });
}
} // namespace hepcat
