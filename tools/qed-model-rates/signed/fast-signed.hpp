// Build a DAG from the arithmetic present in the publication model operand module.
// Resolve model permutations in that DAG, then evaluate several independent kinematics per instruction.
#pragma once
#include "evaluate.hpp"
#include <cstring>
#include <limits>
#include <unordered_map>
namespace signed_fast {
using namespace qed_rate;
struct key {
    int op, a, b, c;
    bool operator==(key k) const { return op == k.op && a == k.a && b == k.b && c == k.c; }
};
struct hash {
    size_t operator()(key v) const {
        uint64_t h = uint32_t(v.op);
        for (auto x : {v.a, v.b, v.c})
            h = (h ^ uint32_t(x)) * 11400714819323198485ull;
        return h ^ (h >> 32);
    }
};
enum { constant, wave, matrixel, pole, scalarprod, add, mul, negate, inverse, realmul, realinv };
struct plan {
    const sector &se;
    std::vector<key> nodes;
    std::unordered_map<key, int, hash> cache;
    std::vector<real> constants;
    std::vector<bool> isreal;
    int zero, one;
    int intern(int op, int a, int b = 0, int c = 0, bool realop = false) {
        key v{op, a, b, c};
        auto f = cache.emplace(v, nodes.size());
        if (f.second) {
            nodes.push_back(v);
            isreal.push_back(realop);
        }
        return f.first->second;
    }
    int scalar(real c) {
        auto it = std::find(constants.begin(), constants.end(), c);
        int i = it - constants.begin();
        if (it == constants.end())
            constants.push_back(c);
        return intern(constant, i, 0, 0, true);
    }
    int negative(int a) {
        if (a == zero)
            return a;
        if (nodes[a].op == negate)
            return nodes[a].a;
        return intern(negate, a, 0, 0, isreal[a]);
    }
    int plus(int a, int b) {
        if (a == zero)
            return b;
        if (b == zero)
            return a;
        if (a > b)
            std::swap(a, b);
        return intern(add, a, b, 0, isreal[a] && isreal[b]);
    }
    int times(int a, int b) {
        if (a == zero || b == zero)
            return zero;
        if (a == one)
            return b;
        if (b == one)
            return a;
        if (a > b)
            std::swap(a, b);
        if (isreal[a] || isreal[b]) {
            if (!isreal[a])
                std::swap(a, b);
            return intern(realmul, a, b, 0, isreal[b]);
        }
        return intern(mul, a, b);
    }
    int power(int a, int e) {
        if (e == 0)
            return one;
        if (e == 1)
            return a;
        if (e < 0)
            return intern(isreal[a] ? realinv : inverse, power(a, -e), 0, 0, isreal[a]);
        auto b = power(a, e / 2), c = times(b, b);
        return e % 2 ? times(c, a) : c;
    }
    using spin = std::array<int, 2>;
    using waves_t = std::array<std::array<spin, 2>, 9>;
    waves_t waveforms{}, projected{};
    int prefactor;
    std::vector<int> terms, counts;
    int matrix(int mask, int upper, int x, int y) { return intern(matrixel, mask, 2 * x + y, upper, x == y); }
    int form(tape const &code, mapping const &legs, int const *masks) {
        std::vector<int> ids;
        ids.reserve(code.ops.size());
        for (auto &o : code.ops) {
            auto a = o.args;
            int v = -1;
            switch (o.kind) {
            case Opcode::constant:
                v = scalar(se.constants[a[0]]);
                break;
            case Opcode::add:
            case Opcode::multiply: {
                v = o.kind == Opcode::add ? zero : one;
                for (int j = 0; j < o.count; ++j)
                    v = o.kind == Opcode::add ? plus(v, ids[a[j]]) : times(v, ids[a[j]]);
                break;
            }
            case Opcode::power:
                v = power(ids[a[0]], a[1]);
                break;
            case Opcode::chain: {
                int l = legs[a[0] / 4], r = legs[a[1] / 4], la = a[0] & 1, ra = a[1] & 1;
                spin L = (a[0] & 2 ? projected : waveforms)[l][la],
                     R = (a[1] & 2 ? projected : waveforms)[r][ra];
                if (la)
                    L = {L[1], negative(L[0])};
                if (!ra)
                    R = {R[1], negative(R[0])};
                for (int j = 2; j < o.count; ++j) {
                    int M = masks[a[j]], upper = ((j % 2) == 0) != bool(la);
                    spin s = L;
                    for (int i = 0; i < 2; ++i)
                        L[i] = plus(times(s[0], matrix(M, upper, 0, i)), times(s[1], matrix(M, upper, 1, i)));
                }
                v = plus(times(L[0], R[0]), times(L[1], R[1]));
                break;
            }
            case Opcode::invariant:
                v = intern(pole, masks[a[0]], a[1], 0, true);
                break;
            case Opcode::dot:
                v = intern(scalarprod, masks[a[0]], masks[a[1]], 0, true);
                break;
            default:
                throw std::runtime_error("unknown opcode");
            }
            ids.push_back(v);
        }
        return ids.at(code.root);
    }
    plan(sector const &s) : se(s) {
        zero = scalar(0);
        one = scalar(1);
        mapping id;
        std::iota(id.begin(), id.end(), 0);
        for (int j = 0; j < se.n; ++j)
            for (int a = 0; a < 2; ++a)
                for (int c = 0; c < 2; ++c)
                    waveforms[j][a][c] = intern(wave, j, a, c);
        projected = waveforms;
        for (auto r : se.rules) {
            auto &dst = projected[r.from][r.angle];
            if (!r.momentum) {
                dst = waveforms[r.to][r.angle];
                continue;
            }
            auto uv = waveforms[r.to][!r.angle];
            int u = uv[0], v = uv[1], M = r.momentum;
            if (r.angle)
                for (int i = 0; i < 2; ++i)
                    dst[i] = plus(times(u, matrix(M, 0, i, 1)), negative(times(v, matrix(M, 0, i, 0))));
            else
                for (int j = 0; j < 2; ++j)
                    dst[j] = plus(times(v, matrix(M, 0, 0, j)), negative(times(u, matrix(M, 0, 1, j))));
        }
        int masks[512];
        map_masks(id, se.n, masks);
        prefactor = form(se.code[0], id, masks);
        for (auto &p : se.perms) {
            map_masks(p.labels, se.n, masks);
            auto term = form(se.code[1], p.labels, masks);
            terms.push_back(term);
            counts.push_back(p.sign);
        }
        cache.clear();
        cache.rehash(0);
    }
};
constexpr int batch = 8;
using lanes = double __attribute__((vector_size(sizeof(double) * batch)));
struct vec {
    lanes re{}, im{};
};
struct program {
    using op = key;
    std::vector<op> rules;
    std::vector<int> sources;
    std::vector<real> constants;
    std::vector<vec> vals;
    std::vector<int> terms, signs;
    int prefactor;
    size_t total;
    explicit program(const plan &p) : constants(p.constants), signs(p.counts), total(p.nodes.size()) {
        // Recycle slots after their final use, keeping the live working set in cache.
        std::vector<int> use(total), ids(total), free;
        auto children = [](op v) {
            return v.op == add || v.op == mul || v.op == realmul          ? 2
                   : v.op == negate || v.op == inverse || v.op == realinv ? 1
                                                                          : 0;
        };
        for (auto o : p.nodes) {
            int c = children(o);
            if (c)
                ++use[o.a];
            if (c == 2)
                ++use[o.b];
        }
        for (auto t : p.terms)
            ++use[t];
        ++use[p.prefactor];
        int used = 0;
        for (size_t i = 0; i < total; ++i) {
            auto o = p.nodes[i];
            int n = children(o);
            auto left = o.a, right = o.b;
            if (n)
                o.a = ids[left];
            if (n == 2)
                o.b = ids[right];
            if (n && !--use[left])
                free.push_back(o.a);
            if (n == 2 && !--use[right])
                free.push_back(o.b);
            int dst;
            if (free.empty())
                dst = used++;
            else {
                dst = free.back();
                free.pop_back();
            }
            ids[i] = dst;
            rules.push_back(o);
            sources.push_back(dst);
            if (!use[i])
                free.push_back(dst);
        }
        for (auto t : p.terms)
            terms.push_back(ids[t]);
        prefactor = ids[p.prefactor];
        vals.resize(used);
    }
    std::array<complex, batch> evaluate(std::array<point, batch> const &pts, int c) {
        std::vector<geometry> gs;
        gs.reserve(batch);
        for (auto &p : pts)
            gs.emplace_back(p, c, true);
        for (size_t i = 0; i < rules.size(); ++i) {
            auto o = rules[i];
            vec r;
            switch (o.op) {
            case constant:
                r.re += static_cast<double>(constants[o.a]);
                break;
            case wave:
                for (int j = 0; j < batch; ++j) {
                    auto z = (o.b ? pts[j].angles : pts[j].squares)[o.a][o.c];
                    r.re[j] = z.real();
                    r.im[j] = z.imag();
                }
                break;
            case matrixel:
                for (int j = 0; j < batch; ++j) {
                    auto z = gs[j].momentum(o.a, o.c).get(o.b / 2, o.b % 2);
                    r.re[j] = z.real();
                    r.im[j] = z.imag();
                }
                break;
            case pole:
                for (int j = 0; j < batch; ++j)
                    r.re[j] = gs[j].mass2(o.a) - o.b * o.b;
                break;
            case scalarprod:
                for (int j = 0; j < batch; ++j)
                    r.re[j] = gs[j].dot(o.a, o.b);
                break;
            case add:
                r.re = vals[o.a].re + vals[o.b].re;
                r.im = vals[o.a].im + vals[o.b].im;
                break;
            case mul:
                r.re = vals[o.a].re * vals[o.b].re - vals[o.a].im * vals[o.b].im;
                r.im = vals[o.a].re * vals[o.b].im + vals[o.a].im * vals[o.b].re;
                break;
            case realmul:
                r.re = vals[o.a].re * vals[o.b].re;
                r.im = vals[o.a].re * vals[o.b].im;
                break;
            case negate:
                r.re = -vals[o.a].re;
                r.im = -vals[o.a].im;
                break;
            case realinv:
                r.re = 1. / vals[o.a].re;
                break;
            case inverse: {
                auto z = vals[o.a];
                auto norm = z.re * z.re + z.im * z.im;
                r.re = z.re / norm;
                r.im = -z.im / norm;
                break;
            }
            }
            vals[sources[i]] = r;
        }
        vec sum, comp;
        for (size_t i = 0; i < terms.size(); ++i) {
            auto z = vals[terms[i]];
            if (signs[i] < 0) {
                z.re = -z.re;
                z.im = -z.im;
            }
            auto a = z.re - comp.re, b = z.im - comp.im, nexta = sum.re + a, nextb = sum.im + b;
            comp.re = (nexta - sum.re) - a;
            comp.im = (nextb - sum.im) - b;
            sum = {nexta, nextb};
        }
        auto f = vals[prefactor];
        std::array<complex, batch> result;
        for (int b = 0; b < batch; ++b)
            result[b] = complex(sum.re[b], sum.im[b]) * complex(f.re[b], f.im[b]);
        return result;
    }
};
} // namespace signed_fast
