// Numerical representation shared by the native library and standalone exports.
// No dependence on GMP, the symbolic algebra, or the SPINAS floating-point ABI.
#pragma once
#include "numerical_tape.hpp"
#include <cmath>
#include <string>

namespace hepcat::graph_detail {
using index = std::uint32_t;
using bits = std::uint64_t;
struct unsupported : std::invalid_argument {
    using std::invalid_argument::invalid_argument;
};
struct number {
    // Keep rational factors split until the evaluator knows its precision.
    long double re = 0, im = 0, re_den = 1, im_den = 1;
    template <class A> void archive(A& a) { a(re, im, re_den, im_den); }
};

enum class function : std::uint8_t {
    literal,
    parameter,
    pi,
    add,
    multiply,
    power,
    root,
    conjugate,
    absolute,
    real,
    imaginary,
    sine,
    cosine,
    tangent,
    exponential,
    logarithm
};
struct scalar {
    function op;
    index x = 0, y = 0;
    number value{};
    template <class A> void archive(A& a) { a(op, x, y, value); }
};

struct end {
    index leg;
    bool angle, upper;
    template <class A> void archive(A& a) { a(leg, angle, upper); }
};
struct chain {
    end left, right;
    bool minus;
    std::vector<index> insertions;
    template <class A> void archive(A& a) { a(left, right, minus, insertions); }
};
enum class kind : std::uint8_t { constant, dot, propagator, trace, chain };
struct input {
    kind op;
    index x = 0, y = 0, z = 0;
    bits left = 0, right = 0; // a single bit for each massive spinor column
    template <class A> void archive(A& a) { a(op, x, y, z, left, right); }
};
struct row {
    std::vector<int> helicities, permutation;
    int sign = 1;
    std::vector<input> inputs;
    numerical_tape tape;
    template <class A> void archive(A& a) { a(helicities, permutation, sign, inputs, tape); }
};

struct color_line {
    index basis;
    number factor;
    std::vector<index> pairs;
    template <class A> void archive(A& a) { a(basis, factor, pairs); }
};
struct color_step {
    index next;
    number weight;
    template <class A> void archive(A& a) { a(next, weight); }
};
struct graph_data {
    std::vector<number> defaults;
    std::vector<scalar> constants;
    std::vector<index> mass;
    std::vector<int> ranks, dimensions;
    index beam1 = 0, beam2 = 1, spin_budget = 0;
    double normalization = 1;
    bool stable = false;
    std::vector<std::vector<int>> momenta;
    std::vector<chain> chains;
    std::vector<std::vector<index>> traces;
    // The upper triangular matrix stores positive pivots on the diagonal
    // and coefficients of the completed squares above the diagonal.
    index basis = 1;
    std::vector<number> metric;
    std::vector<color_line> lines;
    std::vector<color_step> steps;
    std::vector<index> profiles;
    std::vector<number> weights;
    std::vector<row> rows;
    template <class A> void archive(A& a) {
        a(defaults, constants, mass, ranks, dimensions, beam1, beam2, spin_budget, normalization, stable,
          momenta, chains, traces, basis, metric, lines, steps, profiles, weights, rows);
    }
    void validate() const {
        const auto n = mass.size();
        auto check = [](bool ok) {
            if (!ok)
                throw std::invalid_argument("Invalid SPINAS graph");
        };
        check(spin_budget <= (1u << 26));
        check(n >= 3 && beam1 < n && beam2 < n && beam1 != beam2 && ranks.size() == n &&
              dimensions.size() == n && basis && !rows.empty() && std::isfinite(normalization));
        std::vector<bits> masks;
        unsigned columns = 0;
        std::size_t nf = 0, na = 0, assignments = 1;
        for (std::size_t i = 0; i < n; ++i) {
            check(mass[i] < constants.size() && ranks[i] >= 0 && ranks[i] < 64);
            masks.push_back(((bits(1) << ranks[i]) - 1) << columns);
            columns += ranks[i];
            check(columns < 64);
            int d = dimensions[i];
            check(d == 1 || d == 3 || d == 8);
            nf += d == 3;
            na += d == 8;
            if (!profiles.empty()) {
                check(assignments <= profiles.size() / d);
                assignments *= d;
            }
        }
        for (std::size_t i = 0; i < constants.size(); ++i) {
            const auto& s = constants[i];
            check(s.op <= function::logarithm);
            if (s.op == function::parameter)
                check(s.x < defaults.size());
            if (s.op >= function::add)
                check(s.x < i && s.y < i);
        }
        for (auto& m : momenta)
            for (int j : m)
                check(j && j >= -static_cast<long long>(n) && j <= static_cast<long long>(n));
        for (auto& c : chains) {
            check(c.left.leg < n && c.right.leg < n);
            for (index m : c.insertions)
                check(m < momenta.size());
        }
        for (auto& t : traces)
            for (index m : t)
                check(m < momenta.size());
        if (metric.empty())
            check(basis == 1 && !nf && !na);
        else
            check(metric.size() == std::size_t(basis) * basis);
        if (!profiles.empty()) {
            check(profiles.size() == assignments);
            for (index j : profiles)
                check(j < weights.size() / basis);
        } else if (nf || na) {
            check(steps.size() == 48 && nf + 2 * na < 64);
            for (const auto& s : steps)
                check(s.next < 3);
            for (const auto& l : lines) {
                check(l.basis < basis && l.pairs.size() == nf + 2 * na);
                for (std::size_t i = 0; i < l.pairs.size(); ++i)
                    check(l.pairs[i] < l.pairs.size() && l.pairs[l.pairs[i]] == i);
            }
        }
        for (const auto& r : rows) {
            std::vector<bits> dependencies;
            dependencies.reserve(r.inputs.size());
            for (const auto& v : r.inputs)
                dependencies.push_back(v.left | v.right);
            r.tape.validate(&dependencies);
            check(r.helicities.size() == n && r.permutation.size() == n && (r.sign == 1 || r.sign == -1) &&
                  r.inputs.size() == r.tape.input_count() && r.tape.output_count() == basis);
            std::vector<bool> seen(n);
            for (std::size_t i = 0; i < n; ++i) {
                auto j = std::size_t(r.permutation[i]);
                check(j < n && !seen[j] && dimensions[j] == dimensions[i]);
                seen[j] = true;
            }
            for (const input& v : r.inputs) {
                if (v.op != kind::chain)
                    check((v.left | v.right) == 0);
                switch (v.op) {
                case kind::constant:
                    check(v.x < constants.size());
                    break;
                case kind::dot:
                    check(v.x < momenta.size() && v.y < momenta.size());
                    break;
                case kind::propagator:
                    check(v.x < momenta.size() && v.y < constants.size() && v.z < constants.size());
                    break;
                case kind::trace:
                    check(v.x < traces.size());
                    break;
                case kind::chain: {
                    check(v.x < chains.size() && !(v.left & v.right));
                    auto column = [&](index leg, bits bit) {
                        check(masks[leg] ? (bit & masks[leg]) && !(bit & (bit - 1)) : bit == 0);
                    };
                    column(chains[v.x].left.leg, v.left);
                    column(chains[v.x].right.leg, v.right);
                    break;
                }
                default:
                    check(false);
                }
            }
        }
    }
};
} // namespace hepcat::graph_detail
