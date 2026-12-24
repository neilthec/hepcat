#pragma once
#include "numerical_plan.hpp"
#include <functional>
#include <map>
#include <numeric>

namespace hepcat::graph_detail {

// Evaluate every physical projection as the coefficients of one polynomial.
// A node containing d spinors from a leg needs d+1 coefficients, indexed by
// the number of positive columns. Multiplying polynomials does the coherent
// symmetrization. In particular the middle coefficient for a vector is
// a_- b_+ + a_+ b_-, and its squared norm has weight 1/2.
class spin_program {
    struct limit {};
    struct block {
        bits mask = 0;
        index offset = 0, size = 1;
    };
    enum class op { input, zero, one, inverse, conjugate, add, scale, multiply };
    struct command {
        op code;
        index out, a, b, n = 1, m = 1, x = 0, y = 0, size = 0;
    };
    std::vector<command> code;
    std::vector<index> scatter, results;
    std::vector<long double> weights;
    index capacity = 0;

    // Reassociate only the spin sum. Polarized amplitudes retain the
    // supplied arithmetic order. No model or species information is used.
    static numerical_tape factored(const numerical_tape& a) {
        using t = numerical_tape;
        tape_builder b;
        std::vector<index> value;
        value.reserve(a.operation_count());
        index pc = 0;
        for (std::size_t g = 0; g < a.dependencies_.size(); ++g) {
            auto mask = a.dependencies_[g];
            for (auto i = a.group_first_[g]; i < a.group_end(g); ++i) {
                auto o = a.code_[pc++];
                index out;
                if (o == t::zero)
                    out = b.add({});
                else if (o == t::one)
                    out = b.multiply({});
                else if (o == t::load)
                    out = b.input(a.code_[pc++], mask);
                else if (o == t::reciprocal)
                    out = b.inverse(value[a.code_[pc++]]);
                else if (o == t::conj)
                    out = b.conjugate(value[a.code_[pc++]]);
                else {
                    std::vector<index> args;
                    auto n = o >= t::sum ? a.code_[pc++] : 2;
                    args.reserve(n);
                    for (index j = 0; j < n; ++j)
                        args.push_back(value[a.code_[pc++]]);
                    if (o == t::times || o == t::product)
                        out = b.multiply(args);
                    else if (o == t::ratio)
                        out = b.divide(args[0], args[1]);
                    else
                        out = mask ? b.factor_sum(args) : b.add(args);
                }
                value.push_back(out);
            }
        }
        std::vector<index> outputs;
        for (auto i : a.outputs_)
            outputs.push_back(value[i]);
        return b.finish(outputs);
    }
    struct planner {
        using t = numerical_tape;
        spin_program& program;
        const t& tape;
        const std::vector<bits>& masks;
        const std::vector<input>& inputs;
        struct node {
            index opcode, first, n, uses = 0;
            bits mask;
            block value;
            bool emitted = false;
        };
        std::vector<node> nodes;
        std::map<index, std::vector<index>> pool;
        std::map<std::pair<bits, bits>, index> tables;
        std::size_t budget;
        double cost = 0;
        planner(spin_program& p, const numerical_tape& a, const row& r, const std::vector<bits>& m,
                std::size_t size)
            : program(p), tape(a), masks(m), inputs(r.inputs), budget(size) {}
        static unsigned count(bits b) { return __builtin_popcountll(b); }
        index size(bits mask) const {
            std::size_t n = 1;
            for (bits leg : masks) {
                n *= 1 + count(leg & mask);
                if (n > budget)
                    throw limit{};
            }
            return index(n);
        }
        block allocate(bits mask) {
            const index n = size(mask);
            auto& free = pool[n];
            if (!free.empty()) {
                auto offset = free.back();
                free.pop_back();
                return {mask, offset, n};
            }
            if (program.capacity + n > budget)
                throw limit{};
            program.capacity += n;
            return {mask, program.capacity - n, n};
        }
        void release(block b) { pool[b.size].push_back(b.offset); }
        void consume(index i) {
            if (!--nodes[i].uses)
                release(nodes[i].value);
        }
        // Convert mixed-radix indices once for each multiplication shape.
        index map(bits from, bits to) {
            auto [it, fresh] = tables.emplace(std::make_pair(from, to), program.scatter.size());
            if (!fresh)
                return it->second;
            const auto n = size(from);
            if (program.scatter.size() + n > 4 * budget)
                throw limit{};
            for (index i = 0; i < n; ++i) {
                index target = 0, stride = 1, v = i;
                for (auto m : masks) {
                    const auto radix = count(m & from) + 1;
                    target += stride * (v % radix);
                    stride *= count(m & to) + 1;
                    v /= radix;
                }
                program.scatter.push_back(target);
            }
            return it->second;
        }
        block product(block l, block r) {
            if (l.mask & r.mask)
                throw limit{};
            if (r.size < l.size)
                std::swap(l, r);
            auto out = allocate(l.mask | r.mask);
            cost += double(l.size) * r.size;
            if (l.size == 1)
                program.code.push_back({op::scale, out.offset, l.offset, r.offset, r.size});
            else
                program.code.push_back({op::multiply, out.offset, l.offset, r.offset, l.size, r.size,
                                        map(l.mask, out.mask), map(r.mask, out.mask), out.size});
            return out;
        }
        block build(index i, unsigned depth = 0) {
            if (depth > 512)
                throw limit{};
            auto& u = nodes[i];
            if (u.emitted)
                return u.value;
            u.emitted = true;
            auto args = tape.code_.data() + u.first;
            if (u.opcode == t::load) {
                auto out = allocate(u.mask);
                auto& v = inputs[*args];
                // x and y are the strides of the two columns in the output.
                index left = 0, right = 0, stride = 1;
                for (auto m : masks) {
                    if (v.left & m)
                        left = stride;
                    if (v.right & m)
                        right = stride;
                    stride *= count(m & u.mask) + 1;
                }
                program.code.push_back({op::input, out.offset, *args, 0, out.size, 1, left, right});
                return u.value = out;
            }
            if (u.opcode == t::zero || u.opcode == t::one) {
                auto out = allocate(0);
                program.code.push_back({u.opcode == t::one ? op::one : op::zero, out.offset, 0, 0});
                return u.value = out;
            }
            if (u.opcode == t::conj || u.opcode == t::reciprocal) {
                if (u.opcode == t::reciprocal && u.mask)
                    throw limit{};
                auto x = build(*args, depth + 1), out = allocate(u.mask);
                program.code.push_back(
                    {u.opcode == t::conj ? op::conjugate : op::inverse, out.offset, x.offset, 0, x.size});
                consume(*args);
                return u.value = out;
            }
            if (u.opcode == t::plus || u.opcode == t::sum) {
                auto out = allocate(u.mask);
                for (index j = 0; j < u.n; ++j) {
                    auto x = build(args[j], depth + 1);
                    if (x.mask != out.mask)
                        throw limit{};
                    program.code.push_back({op::add, out.offset, x.offset, j, x.size});
                    cost += x.size;
                    consume(args[j]);
                }
                return u.value = out;
            }
            if (u.opcode != t::product && u.opcode != t::times)
                throw limit{};
            std::vector<index> factors(args, args + u.n);
            std::stable_sort(factors.begin(), factors.end(),
                             [&](auto a, auto b) { return count(nodes[a].mask) < count(nodes[b].mask); });
            auto acc = build(factors.front(), depth + 1);
            for (index j = 1; j < u.n; ++j) {
                auto next = product(acc, build(factors[j], depth + 1));
                if (j == 1)
                    consume(factors.front());
                else
                    release(acc);
                consume(factors[j]);
                acc = next;
            }
            return u.value = acc;
        }
        void run() {
            if (!budget || tape.outputs_.empty())
                throw limit{};
            const bits all = std::accumulate(masks.begin(), masks.end(), bits(0), std::bit_or<bits>());
            auto full = size(all);
            nodes.reserve(tape.slots_.size());
            index pc = 0;
            for (std::size_t g = 0; g < tape.dependencies_.size(); ++g) {
                for (auto i = tape.group_first_[g]; i < tape.group_end(g); ++i) {
                    const auto o = tape.code_[pc++];
                    const auto n = o == t::sum || o == t::product                       ? tape.code_[pc++]
                                   : o == t::zero || o == t::one                        ? 0u
                                   : o == t::load || o == t::conj || o == t::reciprocal ? 1u
                                                                                        : 2u;
                    nodes.push_back({o, pc, n, 0, tape.dependencies_[g], {}, false});
                    if (o != t::load)
                        for (index j = 0; j < n; ++j)
                            ++nodes[tape.code_[pc + j]].uses;
                    pc += n;
                }
            }
            for (auto i : tape.outputs_)
                ++nodes[i].uses;
            for (auto i : tape.outputs_) {
                auto root = build(i);
                if (root.mask != all)
                    throw limit{};
                program.results.push_back(root.offset);
            }
            // If the tensor is wider than the cached scalar pass, retain the latter.
            const auto order = tape.spin_order(count(all));
            double scalar = double(nodes.size());
            for (std::size_t g = 0; g < tape.dependencies_.size(); ++g)
                for (std::size_t k = 0; k < order.size(); ++k)
                    if (order[k] & tape.dependencies_[g])
                        scalar += double(tape.group_end(g) - tape.group_first_[g]) *
                                  double(bits(1) << (order.size() - k - 1));
            if (cost > scalar * 1.5)
                throw limit{};
            for (index i = 0; i < full; ++i) {
                long double weight = 1;
                auto digits = i;
                for (auto m : masks) {
                    const auto n = count(m), k = digits % (n + 1);
                    digits /= n + 1;
                    for (unsigned j = 1; j <= k; ++j)
                        weight *= static_cast<long double>(j) / (n + 1 - j);
                }
                program.weights.push_back(weight);
            }
        }
    };

  public:
    spin_program(const row& r, const std::vector<bits>& masks, std::size_t budget) {
        try {
            auto optimized = factored(r.tape);
            planner(*this, optimized, r, masks, budget).run();
        } catch (const limit&) {
            *this = spin_program();
        }
    }
    spin_program() = default;
    std::size_t workspace_size() const { return capacity; }
    // Inputs are read directly from this point's precomputed SPINAS chains.
    template <class C, class Real, class Read, class Squared>
    Real sum(std::vector<C>& workspace, std::vector<C>& basis, Read read, Squared squared) const {
        workspace.resize(capacity);
        C* w = workspace.data();
        for (auto& c : code) {
            auto out = w + c.out;
            switch (c.code) {
            case op::zero:
                *out = 0;
                break;
            case op::one:
                *out = 1;
                break;
            case op::input:
                *out = read(c.a, false, false);
                if (c.x)
                    out[c.x] = read(c.a, true, false);
                if (c.y) {
                    if (c.x == c.y)
                        out[c.y] += read(c.a, false, true);
                    else
                        out[c.y] = read(c.a, false, true);
                }
                if (c.x && c.y)
                    out[c.x + c.y] = read(c.a, true, true);
                break;
            case op::inverse:
                *out = C(1) / w[c.a];
                break;
            case op::conjugate:
                for (index j = 0; j < c.n; ++j)
                    out[j] = std::conj(w[c.a + j]);
                break;
            case op::add:
                if (!c.b)
                    std::copy_n(w + c.a, c.n, out);
                else
                    for (index j = 0; j < c.n; ++j)
                        out[j] += w[c.a + j];
                break;
            case op::scale:
                for (index j = 0; j < c.n; ++j)
                    out[j] = w[c.a] * w[c.b + j];
                break;
            case op::multiply:
                std::fill_n(out, c.size, C{});
                for (index i = 0; i < c.n; ++i) {
                    auto z = w[c.a + i];
                    auto dest = out + scatter[c.x + i];
                    for (index j = 0; j < c.m; ++j)
                        dest[scatter[c.y + j]] += z * w[c.b + j];
                }
                break;
            }
        }
        basis.resize(results.size());
        Real total = 0;
        for (index i = 0; i < weights.size(); ++i) {
            for (std::size_t j = 0; j < results.size(); ++j)
                basis[j] = w[results[j] + i];
            total += Real(weights[i]) * squared(basis.data());
        }
        return total;
    }
};
} // namespace hepcat::graph_detail
