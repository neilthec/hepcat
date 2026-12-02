#include "ordered_retained.hpp"
#include "chart_scalar.hpp"
#include "modular_fit.hpp"

#include <algorithm>
#include <array>

namespace hepcat {
namespace {
using pole_fit::ids;
using pole_fit::tensor;

// Write a vector polarization as two spinor endpoints. A null polarization
// uses one auxiliary endpoint and its normalization bracket. Keeping that
// endpoint independent while matching makes the Ward cancellation testable.
class polarization_words {
    Algebra& a;
    const std::vector<int>& weights;
    const int count;
    std::vector<std::array<Id, 2>> ends;
    std::vector<int> vectors, fermions;
    ids normalizers;
    int budget;
    std::set<Id> seen;
    std::vector<tensor> tensors;

    Id momentum(int leg) { return a.call("Mom", {a.integer(leg + 1)}); }
    void emit(ids factors, int degree) {
        factors.insert(factors.end(), normalizers.begin(), normalizers.end());
        const Id word = a.mul(std::move(factors));
        auto append = [&](Id value, int d) {
            if (!seen.insert(value).second) return;
            if (tensors.size() >= 4096) throw residue_unsupported("polarization numerator budget exhausted");
            tensors.push_back({value, d - static_cast<int>(normalizers.size())});
        };
        append(word, degree);
        if (degree + 2 > budget) return;
        for (int i = 0; i < count - 1; ++i)
            for (int j = i + 1; j < count - 1; ++j) {
                const Id dot = a.call("MomProd", {a.integer(i + 1), a.integer(j + 1)});
                append(a.mul({word, dot}), degree + 2);
            }
    }

    // Pair two polarizations, or contract one with an independent momentum.
    void contract_vectors(std::vector<int> remaining, const ids& factors, int degree) {
        if (remaining.empty()) {
            emit(factors, degree);
            return;
        }
        const int i = remaining.back();
        remaining.pop_back();
        for (std::size_t h = 0; h < remaining.size(); ++h) {
            const int j = remaining[h];
            auto rest = remaining;
            rest.erase(rest.begin() + h);
            auto next = factors;
            for (int ch : {0, 1})
                next.push_back(a.call("SpinorChain", {ends[i][ch], ends[j][ch]}));
            contract_vectors(std::move(rest), next, degree);
        }
        if (degree == budget) return;
        for (int k = 0; k < count - 1; ++k) {
            if (k == i) continue;
            auto next = factors;
            next.push_back(a.call("SpinorChain", {ends[i][0], momentum(k), ends[i][1]}));
            contract_vectors(remaining, next, degree + 1);
        }
    }

    // Anticommuting adjacent slashes gives the reversed word and their
    // scalar contraction. The contractions are already enumerated above.
    // Order the insertions, and use the two endpoint Dirac equations.
    void open_word(const std::vector<int>& remaining, const ids& factors, const ids& chain,
                   int chirality, int degree, int previous) {
        const int left = fermions.front(), right = fermions.back();
        if (allows(right, chirality)) {
            auto closed = chain;
            closed.push_back(ends[right][chirality]);
            auto next = factors;
            next.push_back(a.call("SpinorChain", std::move(closed)));
            contract_vectors(remaining, next, degree);
        }
        for (std::size_t h = 0; h < remaining.size(); ++h) {
            const int leg = remaining[h];
            if (count + leg <= previous) continue;
            auto rest = remaining;
            rest.erase(rest.begin() + h);
            auto closed = chain;
            closed.push_back(ends[leg][chirality]);
            auto next = factors;
            next.push_back(a.call("SpinorChain", std::move(closed)));
            open_word(rest, next, {ends[leg][1 - chirality]}, 1 - chirality, degree, count + leg);
        }
        if (degree == budget) return;
        for (int j = previous + 1; j < count - 1; ++j) {
            if (j == left || j == right) continue;
            auto next = chain;
            next.push_back(momentum(j));
            open_word(remaining, factors, next, 1 - chirality, degree + 1, j);
        }
    }

    bool allows(int leg, int chirality) const {
        return a.masses()[leg] != a.integer(0) || (weights[leg] > 0) == (chirality == 0);
    }

  public:
    polarization_words(Algebra& tree, const std::vector<int>& spins, const std::vector<int>& helicities, int degree)
        : a(tree), weights(helicities), count(spins.size()), ends(count), budget(degree) {
        for (int leg = 0; leg < count; ++leg) {
            if (spins[leg] == 2) vectors.push_back(leg);
            if (spins[leg] == 1) fermions.push_back(leg);
            const bool massless = a.masses()[leg] == a.integer(0);
            for (int ch : {0, 1}) {
                const bool auxiliary = spins[leg] == 2 && massless && !allows(leg, ch);
                const Id type = a.atom(auxiliary ? "\"Xi\"" : massless ? "\"Helicity\"" : "\"Spin\"");
                const Id side = a.atom(ch ? "\"Square\"" : "\"Angle\""), k = a.integer(leg + 1);
                ends[leg][ch] = a.call("Spinor", {type, side, k});
                if (auxiliary) {
                    const Id physical = a.call("Spinor", {a.atom("\"Helicity\""), side, k});
                    normalizers.push_back(a.pow(a.call("SpinorChain", {ends[leg][ch], physical}), -1));
                }
            }
        }
    }
    std::vector<tensor> enumerate() {
        if (fermions.empty()) contract_vectors(vectors, {}, 0);
        else if (fermions.size() == 2)
            for (int ch : {0, 1})
                if (allows(fermions.front(), ch))
                    open_word(vectors, {}, {ends[fermions.front()][ch]}, ch, 0, -1);
        return std::move(tensors);
    }
};
} // namespace

std::vector<pole_fit::tensor> ordered_polarization_words(Algebra& a, const std::vector<int>& spins,
                                                        const std::vector<int>& weights, int degree) {
    if (weights.size() != spins.size() || spins.size() != a.masses().size())
        throw std::invalid_argument("inconsistent polarization wavefunctions");
    return polarization_words(a, spins, weights, degree).enumerate();
}
using namespace pole_fit;

// Model parameters and spinor tensors must have common coefficients on every
// cut chart. Solving for the tensors first at fixed masses can choose dependent
// columns whose coefficients acquire artificial mass denominators.
std::optional<Id> fit_ordered_polarization_masses(
    Algebra& a, const cut& c, Id seed, const std::vector<tensor>& tensors, const std::set<Id>& masses,
    Id unit, int pairs, parameter_grid& points, const samples& controls, factorization_report& report,
    const std::vector<int>& spins) {
    using system = fit_detail::modular_system;
    if (tensors.empty()) return {};
    const auto scalars = ordered_polarization_couplings(a, c, seed, masses, unit, points[0]);
    if (scalars.empty()) return {};
    std::set<Id> external_fermion_masses;
    int massive_vectors = 0;
    for (std::size_t k = 0; k < spins.size(); ++k) {
        if (a.masses()[k] == a.integer(0)) continue;
        if (spins[k] == 1) external_fermion_masses.insert(a.masses()[k]);
        if (spins[k] == 2) ++massive_vectors;
    }
    // Retain dimensionless ratios of vector masses in the lower amplitudes.
    // A mass multiplying an external fermion chirality flip is included with
    // every other allowed monomial of the required total degree below.
    auto strip_fermion_masses = [&](auto self, Id x) -> Id {
        if (external_fermion_masses.count(x)) return unit;
        const auto v = a.node(x);
        if (v.head == "Power") return a.call(v.head, {self(self, v.args[0]), v.args[1]});
        if (v.head != "Times") return x;
        ids factors;
        for (Id arg : v.args) factors.push_back(self(self, arg));
        return a.mul(factors);
    };
    ids couplings;
    for (Id q : scalars) couplings.push_back(strip_fermion_masses(strip_fermion_masses, q));
    const auto common = couplings.front();
    // A simple selected propagator raises the numerator dimension from 4 - n to 6 - n.
    const auto norm = a.mul({a.pow(unit, -massive_vectors), a.pow(c.propagator, -1), common});
    // Model relations can make distinct mass monomials dependent. Keep a
    // common independent set for every word of the same mass dimension.
    struct block {
        ids factors;
        std::map<std::size_t, std::vector<system::word>> values;
    };
    std::map<int, block> blocks;
    auto scalar_block = [&](int degree) -> block& {
        auto [where, fresh] = blocks.try_emplace(degree);
        auto& b = where->second;
        if (!fresh) return b;
        std::set<Id> unique;
        auto multisets = [&](auto self, auto first, int left, Id monomial) -> void {
            if (!left) {
                for (Id q : couplings)
                    unique.insert(a.mul({q, a.pow(common, -1), monomial}));
                return;
            }
            for (auto it = first; it != masses.end(); ++it)
                if (*it != a.integer(0)) self(self, it, left - 1, a.mul({monomial, *it}));
        };
        multisets(multisets, masses.begin(), degree, a.integer(1));
        if (unique.size() > 512) throw residue_unsupported("polarized mass polynomial budget exhausted");
        ids all(unique.begin(), unique.end());
        std::stable_sort(all.begin(), all.end(), [&](Id l, Id r) {return a.cost(l)<a.cost(r);});
        system independent(all.size());
        for (std::size_t j = 0; j < all.size() + 12; ++j) {
            chart_detail::Parameters params(a, 0, points[j]);
            std::vector<system::word> row;
            for (Id value : all) {
                auto q = params.value(value);
                if (!q.rational()) throw residue_unsupported("incompatible scalar phases in the polarized basis");
                row.push_back(system::field(q.c[0]));
            }
            row.push_back(0);
            independent.add_row(std::move(row));
        }
        for (std::size_t j = 0; j < all.size(); ++j)
            if (!independent.echelon()[j].empty()) b.factors.push_back(all[j]);
        return b;
    };
    // Several spinor words can use the same dimensionful scalar basis.
    struct term {
        Id shape;
        block* scalars;
    };
    std::vector<term> terms;
    ids probe{c.target, seed};
    std::size_t width = 0;
    for (const auto& t : tensors) {
        int degree = 6 - static_cast<int>(spins.size()) - pairs - t.insertions + massive_vectors;
        if (degree < 0 || degree > 3) continue;
        auto& b = scalar_block(degree);
        if (b.factors.empty()) continue;
        width += b.factors.size();
        if (width > 7500) return {};
        auto shape = a.mul({t.expression, norm});
        terms.push_back({shape, &b});
        probe.push_back(shape);
    }
    if (!width) return {};
    report.candidates += width;
    system equations(width);
    // Distinct mass assignments are interleaved with nonsingular spin and
    // momentum samples. Keep the model matrix separate from the spinor rows.
    std::size_t grid = 37;
    for (const auto& entry : blocks) grid = std::max(grid, entry.second.factors.size() + 8);
    for (std::size_t j = 0; j < 3 * width + 64; ++j) try {
        auto index = (j / 3) % grid;
        const auto& point = points[index];
        auto sample = modular_residue_sample(a, c.shell, probe, 75611 + j, point);
        std::vector<system::word> row;
        row.reserve(width + 1);
        for (auto& entry : blocks) {
            auto& b = entry.second;
            if (b.values.count(index)) continue;
            chart_detail::Parameters params(a, 0, point);
            std::vector<system::word> values;
            for (Id s : b.factors) {
                auto q = params.value(s);
                if (!q.rational()) return {};
                values.push_back(system::field(q.c[0]));
            }
            b.values.emplace(index, std::move(values));
        }
        for (std::size_t k = 0; k < terms.size(); ++k)
            for (auto v : terms[k].scalars->values.at(index))
                row.push_back(system::product(v, sample[k + 2]));
        const auto target = sample[0], current = sample[1];
        row.push_back(target >= current ? target - current : target + (system::prime - current));
        ++report.training_samples;
        if (!equations.add_row(std::move(row))) return {};
        if ((j + 1) % 31 != 0) continue;
        auto solution = equations.solution();
        if (!solution) continue;
        ids sum;
        std::size_t k = 0;
        for (auto& t : terms) {
            ids coeff;
            for (Id value : t.scalars->factors) {
                const auto& q = (*solution)[k++];
                if (q != 0) coeff.push_back(a.mul({a.exact(q), value}));
            }
            if (!coeff.empty()) sum.push_back(a.mul({a.add(coeff), t.shape}));
        }
        Id corr = a.add(sum);
        if (agrees(a, c, a.add({seed, corr}), controls, 73121, report)) return corr;
    } catch (const residue_singular&) {
        // Try another chart on the same physical cut.
    }
    return {};
}
} // namespace hepcat
