// Evaluate a family-specific compiled HEPCAT amplitude program with SPINAS.
#pragma once
#include "format.hpp"
#include "spinas.h"
#include "validation_numeric.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <numeric>
#include <stdexcept>
#include <vector>
namespace qed_rate {
using hepcat::validation::point;
using real = ldouble;
using complex = cdouble;
using spinor = spinas::cvector;
using matrix = spinas::cmatrix;
using mapping = std::array<int, 9>;
inline int pop(int v) { return __builtin_popcount(unsigned(v)); }
inline int bitindex(int v) { return __builtin_ctz(unsigned(v)); }
inline int power2(int x) { return 1 << x; }
inline spinor raised(const spinor &v) { return {v.get(1), -v.get(0)}; }
inline spinor column(const hepcat::validation::spinor &s) { return {s[0], s[1]}; }
inline int select_bits(int value, int source, int target) {
    int result = 0, index = 0;
    for (int d = 0; source; source &= source - 1, ++d) {
        int bit = source & -source;
        if (target & bit) {
            result |= ((value >> d) & 1) << index;
            ++index;
        }
    }
    return result;
}
// All labels in the evaluator are zero-based. Standard SPINAS wavefunctions use
// future-pointing momenta; crossing an outgoing leg flips its square column.
struct geometry {
    const point &p;
    int n, charged;
    using columns = std::array<spinor, 2>;
    std::array<std::array<columns, 2>, 9> waves{};
    std::vector<std::array<matrix, 2>> matrices;
    std::array<unsigned, 512> matrix_index;
    std::array<bool, 512> built{}, invariant_ready{};
    std::array<real, 512> invariants{};
    geometry(const point &input, int charged_legs, bool use_supplied = false)
        : p(input), n(input.masses.size()), charged(charged_legs) {
        for (int i = 0; i < n; ++i) {
            if (use_supplied) {
                waves[i][1][0] = column(p.angles[i]);
                waves[i][0][0] = column(p.squares[i]);
                continue;
            }
            ldouble crossing = i < 2 ? 1 : -1;
            ldouble q[4];
            for (int j = 0; j < 4; ++j)
                q[j] = crossing * p.momenta[i][j];
            spinas::particle leg(p.masses[i]);
            leg.set_momentum(q);
            if (i < charged) {
                for (int s = 0; s < 2; ++s) {
                    waves[i][1][s] = leg.rangle(s ? 1 : -1);
                    waves[i][0][s] = crossing * leg.lsquare(s ? 1 : -1);
                }
            } else {
                waves[i][1][0] = leg.rangle();
                waves[i][0][0] = crossing * leg.lsquare();
            }
        }
    }
    const matrix &momentum(int mask, bool upper) {
        if (!built[mask]) {
            ldouble q[4]{};
            for (int b = mask; b; b &= b - 1) {
                int i = bitindex(b);
                for (int j = 0; j < 4; ++j)
                    q[j] += p.momenta[i][j];
            }
            matrix_index[mask] = matrices.size();
            matrices.push_back({matrix(q, false), matrix(q, true)});
            built[mask] = true;
        }
        return matrices[matrix_index[mask]][upper];
    }
    real dot(int a, int b) const {
        real z = 0;
        for (int i = a; i; i &= i - 1)
            for (int j = b; j; j &= j - 1)
                z += p.scalar_products[bitindex(i) * n + bitindex(j)];
        return z;
    }
    real mass2(int mask) {
        if (!invariant_ready[mask]) {
            invariants[mask] = dot(mask, mask);
            invariant_ready[mask] = true;
        }
        return invariants[mask];
    }
};
// Permutation of the representative numerator, including identical-fermion sign.
struct perm {
    mapping labels{};
    int sign = 1;
    std::vector<unsigned char> rootstates;
};
struct rule {
    int angle, from, to, momentum;
};
struct op {
    Opcode kind;
    int count, mask = 0, leftcol = 0, rightcol = 0;
    size_t offset;
    const int *args;
    std::vector<std::vector<unsigned char>> subs;
};
// The on-disk tape is immutable. Each execution has storage only for the massive
// spin combinations on which the corresponding intermediate expression depends.
struct tape {
    std::vector<op> ops;
    std::vector<complex> slots;
    int root;
    tape(const int *&w, int charged) {
        int words = *w++;
        root = *w++;
        auto end = w + words;
        size_t space = 0;
        while (w != end) {
            auto kind = static_cast<Opcode>(*w++);
            int count = *w++;
            op x{kind, count};
            x.args = w;
            x.offset = space;
            if (kind == Opcode::add || kind == Opcode::multiply || kind == Opcode::power) {
                int children = kind == Opcode::power ? 1 : count;
                for (int j = 0; j < children; ++j)
                    x.mask |= ops.at(w[j]).mask;
                for (int j = 0; j < children; ++j) {
                    int child = ops[w[j]].mask;
                    x.subs.emplace_back();
                    auto &idx = x.subs.back();
                    if (child && child != x.mask)
                        for (int s = 0; s < power2(pop(x.mask)); ++s)
                            idx.push_back(select_bits(s, x.mask, child));
                }
            } else if (kind == Opcode::chain) {
                int l = w[0] / 4, r = w[1] / 4;
                if (l < charged)
                    x.mask |= 1 << l;
                if (r < charged)
                    x.mask |= 1 << r;
                x.leftcol = 1 << pop(x.mask & ((1 << l) - 1));
                x.rightcol = 1 << pop(x.mask & ((1 << r) - 1));
            }
            space += power2(pop(x.mask));
            ops.push_back(std::move(x));
            w += count;
        }
        slots.resize(space);
    }
    // Each subexpression is evaluated once for every spin column on which it depends.
    const complex *run(geometry &g, const mapping &leg, const int *mapped,
                       const std::array<std::array<spinor, 2>, 9> &projected, const real *constants,
                       bool single) {
        for (const auto &x : ops) {
            const int *a = x.args;
            complex *v = slots.data() + x.offset;
            int states = single ? 1 : power2(pop(x.mask));
            switch (x.kind) {
            case Opcode::constant:
                *v = constants[a[0]];
                break;
            case Opcode::add:
            case Opcode::multiply: {
                bool plus = x.kind == Opcode::add;
                std::fill(v, v + states, plus ? complex(0) : complex(1));
                for (int j = 0; j < x.count; ++j) {
                    const auto &child = ops[a[j]];
                    const complex *z = slots.data() + child.offset;
                    const auto &idx = x.subs[j];
                    if (!child.mask || single) {
                        auto c = *z;
                        if (plus)
                            for (int s = 0; s < states; ++s)
                                v[s] += c;
                        else
                            for (int s = 0; s < states; ++s)
                                v[s] *= c;
                    } else if (idx.empty()) {
                        if (plus)
                            for (int s = 0; s < states; ++s)
                                v[s] += z[s];
                        else
                            for (int s = 0; s < states; ++s)
                                v[s] *= z[s];
                    } else {
                        if (plus)
                            for (int s = 0; s < states; ++s)
                                v[s] += z[idx[s]];
                        else
                            for (int s = 0; s < states; ++s)
                                v[s] *= z[idx[s]];
                    }
                }
                break;
            }
            case Opcode::power: {
                auto *z = slots.data() + ops[a[0]].offset;
                int exp = a[1];
                for (int s = 0; s < states; ++s) {
                    auto b = z[s];
                    if (exp == -1) {
                        v[s] = real(1) / b;
                        continue;
                    }
                    if (exp == 2) {
                        v[s] = b * b;
                        continue;
                    }
                    auto t = complex(1);
                    for (int j = std::abs(exp); j; j >>= 1, b *= b)
                        if (j & 1)
                            t *= b;
                    v[s] = exp < 0 ? real(1) / t : t;
                }
                break;
            }
            case Opcode::chain: {
                int left = leg[a[0] / 4], right = leg[a[1] / 4], la = a[0] & 1, ra = a[1] & 1;
                auto c = [&](int ep, int i, int s) -> const spinor & {
                    return ep & 2 ? projected[i][ep & 1] : g.waves[i][ep & 1][s];
                };
                for (int s = 0; s < states; ++s) {
                    auto l = c(a[0], left, left < g.charged && (s & x.leftcol));
                    auto r = c(a[1], right, right < g.charged && (s & x.rightcol));
                    if (la)
                        l = raised(l);
                    if (!ra)
                        r = raised(r);
                    for (int j = 2; j < x.count; ++j)
                        l = l * g.momentum(mapped[a[j]], ((j % 2) == 0) != bool(la));
                    v[s] = l * r;
                }
                break;
            }
            case Opcode::invariant:
                *v = g.mass2(mapped[a[0]]) - a[1] * a[1];
                break;
            case Opcode::dot:
                *v = g.dot(mapped[a[0]], mapped[a[1]]);
                break;
            default:
                throw std::runtime_error("Unknown amplitude instruction");
            }
        }
        return slots.data() + ops.at(root).offset;
    }
};
inline void map_masks(const mapping &p, int n, int *out) {
    out[0] = 0;
    for (int j = 0; j < n; ++j)
        for (int mask = 0; mask < (1 << j); ++mask)
            out[(1 << j) + mask] = out[mask] | (1 << p[j]);
}
// One canonical photon-helicity row with its common factor and signed orbit.
struct sector {
    int n, c;
    std::vector<rule> rules;
    std::vector<perm> perms;
    std::vector<tape> code;
    const real *constants;
    sector(int n_, int c_, const int *&w, const real *constant)
        : n(n_), c(c_), constants(constant) {
        int ng = *w++;
        std::vector<int> groups(w, w + ng);
        w += ng;
        int nr = *w++;
        for (int i = 0; i < nr; ++i) {
            rules.push_back({w[0], w[1], w[2], w[3]});
            w += 4;
        }
        code.emplace_back(w, c);
        code.emplace_back(w, c);
        perm start;
        std::iota(start.labels.begin(), start.labels.end(), 0);
        auto expand = [&](auto &&self, unsigned level, perm p) -> void {
            if (level == groups.size()) {
                int rootmask = code[1].ops[code[1].root].mask;
                for (int s = 0; s < (1 << c); ++s) {
                    int local = 0;
                    for (int j = 0; j < c; ++j)
                        local |= ((s >> p.labels[j]) & 1) << j;
                    p.rootstates.push_back(select_bits(local, (1 << c) - 1, rootmask));
                }
                perms.push_back(std::move(p));
                return;
            }
            int group = groups[level];
            std::vector<int> labels;
            for (int i = 0; i < n; ++i)
                if (std::abs(group) & (1 << i))
                    labels.push_back(i);
            auto order = labels;
            do {
                auto q = p;
                for (unsigned i = 0; i < order.size(); ++i) {
                    q.labels[labels[i]] = order[i];
                    if (group < 0)
                        for (unsigned j = 0; j < i; ++j)
                            if (order[j] > order[i])
                                q.sign *= -1;
                }
                self(self, level + 1, q);
            } while (std::next_permutation(order.begin(), order.end()));
        };
        expand(expand, 0, start);
    }
    // The common factor and substitutions use the fixed canonical momenta. Only the
    // representative numerator sees the relabeling associated with each permutation.
    void amplitudes(geometry &g, const mapping &base, complex *sums, bool single) {
        const int states = single ? 1 : (1 << c);
        int base_masks[512], mapped[512];
        map_masks(base, n, base_masks);
        std::array<std::array<spinor, 2>, 9> projected;
        for (int j = c; j < n; ++j)
            for (int a = 0; a < 2; ++a)
                projected[j][a] = g.waves[j][a][0];
        for (auto r : rules) {
            int dst = base[r.from], src = base[r.to];
            if (!r.momentum) {
                projected[dst][r.angle] = g.waves[src][r.angle][0];
                continue;
            }
            // These are HEPCAT's LegOrbit reference-spinor substitutions.
            auto q = g.momentum(base_masks[r.momentum], false);
            auto w = g.waves[src][!r.angle][0];
            auto u = w.get(0), v = w.get(1);
            projected[dst][r.angle] =
                r.angle
                    ? spinor(u * q.get(0, 1) - v * q.get(0, 0), u * q.get(1, 1) - v * q.get(1, 0))
                    : spinor(v * q.get(0, 0) - u * q.get(1, 0), v * q.get(0, 1) - u * q.get(1, 1));
        }
        auto common = code[0].run(g, base, base_masks, projected, constants, single)[0];
        if (code[0].ops[code[0].root].mask)
            throw std::runtime_error("Spin dependent common factor");
        std::fill(sums, sums + states, complex(0));
        std::array<complex, 256> compensation{};
        for (const auto &p : perms) {
            mapping labels;
            for (int i = 0; i < n; ++i)
                labels[i] = base[p.labels[i]];
            map_masks(labels, n, mapped);
            auto z = code[1].run(g, labels, mapped, projected, constants, single);
            for (int s = 0; s < states; ++s) {
                auto term = real(p.sign) * z[single ? 0 : p.rootstates[s]] - compensation[s];
                auto next = sums[s] + term;
                compensation[s] = (next - sums[s]) - term;
                sums[s] = next;
            }
        }
        for (int s = 0; s < states; ++s)
            sums[s] *= common;
    }
};
struct family {
    int n, k;
    std::vector<sector> rows;
    family(int legs, int pairs, const int *words, const real *constants) : n(legs), k(pairs) {
        if (n < 4 || n > 9 || k < 1 || 2 * k > n)
            throw std::invalid_argument("Unsupported QED family");
        for (int j = 0; j <= n - 2 * k; ++j)
            rows.emplace_back(n, 2 * k, words, constants);
    }
    complex signed_canonical(const point &p, int negatives) {
        if (p.masses.size() != static_cast<size_t>(n))
            throw std::invalid_argument("Wrong phase-space multiplicity");
        geometry g(p, 2 * k, true);
        mapping base;
        std::iota(base.begin(), base.end(), 0);
        complex out;
        rows.at(negatives).amplitudes(g, base, &out, true);
        return out;
    }
    real rate(const point &p, std::vector<real> *helicities = nullptr) {
        if (p.masses.size() != static_cast<size_t>(n))
            throw std::invalid_argument("Wrong phase-space multiplicity");
        geometry g(p, 2 * k);
        int c = 2 * k, photons = n - c;
        real total = 0;
        if (helicities)
            helicities->resize(1 << photons);
        for (int mask = 0; mask < (1 << photons); ++mask) {
            mapping base;
            std::iota(base.begin(), base.end(), 0);
            int index = c;
            for (int sign = 0; sign < 2; ++sign)
                for (int i = 0; i < photons; ++i)
                    if (((mask >> i) & 1) == sign)
                        base[index++] = c + i;
            std::array<complex, 256> sums;
            rows[pop(mask)].amplitudes(g, base, sums.data(), false);
            real polarized = 0;
            for (int s = 0; s < (1 << c); ++s)
                polarized += std::norm(sums[s]);
            if (helicities)
                (*helicities)[(1 << photons) - 1 - mask] = polarized; // positive-helicity bits
            total += polarized;
        }
        return total / (4 * std::tgamma(1 + photons) * std::pow(std::tgamma(k), 2));
    }
};
} // namespace qed_rate
