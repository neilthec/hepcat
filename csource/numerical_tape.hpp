// Reusable arithmetic for the spinor graph. Physical input slots and the
// meaning of the spin bits belong to the caller. No process-specific code.
#pragma once

#include <algorithm>
#include <complex>
#include <cstdint>
#include <limits>
#include <map>
#include <stdexcept>
#include <utility>
#include <vector>

namespace hepcat::graph_detail {

class numerical_tape {
    friend class tape_builder;
    friend class spin_program;
    using word = std::uint32_t;
    using mask = std::uint64_t;
    enum opcode : word { load, zero, one, reciprocal, conj, plus, times, ratio, sum, product };

    // An instruction has an implicit destination, followed by its operands.
    // The compact layout uses the same code with a last-use slot map.
    word inputs_ = 0, workspace_ = 0;
    std::vector<word> code_, slots_, outputs_;
    std::vector<word> group_first_, group_pc_;
    std::vector<mask> dependencies_;

    template <bool Compact, std::size_t Width, class C>
    void run(const C* inputs, C* scratch, std::size_t lanes, word first, word end, word pc) const {
        const auto width = Width ? Width : lanes;
        const auto reg = [&](word i) { return scratch + (Compact ? slots_[i] : i) * width; };
        const auto* op = code_.data() + pc;
        for (word i = first; i < end; ++i) {
            C* out = reg(i);
            // A last-use input may double as the output. Read a complete lane
            // before writing it, including when an operand occurs twice.
            switch (*op++) {
            case load:
                std::copy_n(inputs + *op++ * width, width, out);
                break;
            case zero:
                std::fill_n(out, width, C(0));
                break;
            case one:
                std::fill_n(out, width, C(1));
                break;
            case reciprocal: {
                const C* a = reg(*op++);
                for (std::size_t k = 0; k < width; ++k)
                    out[k] = C(1) / a[k];
                break;
            }
            case conj: {
                const C* a = reg(*op++);
                for (std::size_t k = 0; k < width; ++k)
                    out[k] = std::conj(a[k]);
                break;
            }
            case plus: {
                const C *a = reg(*op++), *b = reg(*op++);
                for (std::size_t k = 0; k < width; ++k)
                    out[k] = a[k] + b[k];
                break;
            }
            case times: {
                const C *a = reg(*op++), *b = reg(*op++);
                for (std::size_t k = 0; k < width; ++k)
                    out[k] = a[k] * b[k];
                break;
            }
            case ratio: {
                const C *a = reg(*op++), *b = reg(*op++);
                for (std::size_t k = 0; k < width; ++k)
                    out[k] = a[k] / b[k];
                break;
            }
            case sum:
            case product: {
                const bool add = op[-1] == sum;
                const word n = *op++;
                for (std::size_t k = 0; k < width; ++k) {
                    C z = reg(op[0])[k];
                    if (add) {
                        for (word j = 1; j < n; ++j)
                            z += reg(op[j])[k];
                    } else {
                        for (word j = 1; j < n; ++j)
                            z *= reg(op[j])[k];
                    }
                    out[k] = z;
                }
                op += n;
                break;
            }
            }
        }
    }

    word group_end(std::size_t g) const {
        return g + 1 == dependencies_.size() ? word(slots_.size()) : group_first_[g + 1];
    }

    template <std::size_t Width, class C>
    void cached(const C* inputs, std::size_t lanes, C* cache, C* out, mask changed, bool initialize) const {
        if (initialize) {
            run<false, Width>(inputs, cache, lanes, 0, word(slots_.size()), 0);
        } else {
            for (std::size_t g = 0; g < dependencies_.size(); ++g) {
                if (!(dependencies_[g] & changed))
                    continue;
                run<false, Width>(inputs, cache, lanes, group_first_[g], group_end(g), group_pc_[g]);
            }
        }
        const auto width = Width ? Width : lanes;
        for (word r : outputs_) {
            if constexpr (Width == 1)
                *out++ = cache[r];
            else {
                std::copy_n(cache + r * width, width, out);
                out += width;
            }
        }
    }

    template <class C> void check_batch(std::size_t lanes, std::size_t registers) const {
        const auto count = std::max({input_count(), output_count(), registers});
        if (lanes > std::numeric_limits<std::size_t>::max() / count / sizeof(C))
            throw std::length_error("Numerical graph batch too large");
    }

  public:
    std::size_t input_count() const { return inputs_; }
    std::size_t output_count() const { return outputs_.size(); }
    std::size_t operation_count() const { return slots_.size(); } // includes loads
    std::size_t cache_size() const { return slots_.size(); }
    std::size_t workspace_size() const { return workspace_; }
    std::size_t bytes() const {
        return sizeof(*this) +
               sizeof(word) * (code_.capacity() + slots_.capacity() + outputs_.capacity() +
                               group_first_.capacity() + group_pc_.capacity()) +
               sizeof(mask) * dependencies_.capacity();
    }

    // A reflected Gray code toggles its low bits most often. Assign these
    // toggles to the cheapest spins. Each dependent instruction counts once,
    // including loads. Ties retain ascending bit order. Compute once per tape.
    std::vector<mask> spin_order(unsigned n) const {
        if (n > std::numeric_limits<mask>::digits)
            throw std::invalid_argument("Too many numerical graph spin bits");
        std::vector<std::pair<word, mask>> ranked;
        ranked.reserve(n);
        for (unsigned i = 0; i < n; ++i) {
            const mask bit = mask(1) << i;
            word cost = 0;
            for (std::size_t g = 0; g < dependencies_.size(); ++g)
                if (dependencies_[g] & bit)
                    cost += group_end(g) - group_first_[g];
            ranked.emplace_back(cost, bit);
        }
        std::sort(ranked.begin(), ranked.end());
        std::vector<mask> order;
        order.reserve(n);
        for (const auto& item : ranked)
            order.push_back(item.second);
        return order;
    }

    // All arrays are separate. No per-point allocation or mutation of the tape.
    // C is std::complex<Real>. Each caller owns its scratch or persistent cache.
    template <class C> void evaluate(const C* inputs, C* scratch, C* outputs) const {
        if (outputs_.empty())
            return;
        run<true, 1>(inputs, scratch, 1, 0, word(slots_.size()), 0);
        for (word r : outputs_)
            *outputs++ = scratch[slots_[r]];
    }

    // Both inputs and outputs are slot-major. For example, the k-th point
    // uses inputs[slot*lanes+k]. Scratch holds workspace_size()*lanes values.
    template <class C> void evaluate_batch(const C* inputs, std::size_t lanes, C* scratch, C* outputs) const {
        if (lanes == 0 || outputs_.empty())
            return;
        if (lanes == 1)
            return evaluate(inputs, scratch, outputs);
        check_batch<C>(lanes, workspace_size());
        const auto n = word(slots_.size());
        if (lanes == 4)
            run<true, 4>(inputs, scratch, lanes, 0, n, 0);
        else if (lanes == 8)
            run<true, 8>(inputs, scratch, lanes, 0, n, 0);
        else
            run<true, 0>(inputs, scratch, lanes, 0, n, 0);
        for (word r : outputs_) {
            std::copy_n(scratch + slots_[r] * lanes, lanes, outputs);
            outputs += lanes;
        }
    }

    // Initialize every register on a new point or whenever parameters change.
    template <class C> void evaluate_cached(const C* inputs, C* cache, C* outputs) const {
        if (outputs_.empty())
            return;
        cached<1>(inputs, 1, cache, outputs, 0, true);
    }

    // A change of external spin affects only its dependent groups. Values for
    // the other groups survive even if a temporary workspace could alias them.
    template <class C> void evaluate_cached(const C* inputs, C* cache, C* outputs, mask changed) const {
        cached<1>(inputs, 1, cache, outputs, changed, false);
    }

    // Keep cache_size()*lanes values, register-major. Initialize on a new
    // batch or a change of lane count, parameters, or momenta. For further
    // spins pass the union of bits changed across lanes and initialize=false.
    template <class C>
    void evaluate_cached_batch(const C* inputs, std::size_t lanes, C* cache, C* outputs,
                               mask changed = ~mask(0), bool initialize = true) const {
        if (lanes == 0 || outputs_.empty())
            return;
        if (lanes == 1)
            return cached<1>(inputs, lanes, cache, outputs, changed, initialize);
        check_batch<C>(lanes, cache_size());
        if (lanes == 4)
            cached<4>(inputs, lanes, cache, outputs, changed, initialize);
        else if (lanes == 8)
            cached<8>(inputs, lanes, cache, outputs, changed, initialize);
        else
            cached<0>(inputs, lanes, cache, outputs, changed, initialize);
    }

    template <class Archive> void archive(Archive& a) {
        a(inputs_, workspace_, code_, slots_, outputs_, group_first_, group_pc_, dependencies_);
    }

    // Check both execution layouts after reading an archive. A valid input
    // must still occupy its assigned slot when its last consumer reads it.
    void validate(const std::vector<mask>* dependencies = nullptr) const {
        auto check = [](bool ok) {
            if (!ok)
                throw std::invalid_argument("Invalid numerical graph tape");
        };
        constexpr word limit = std::numeric_limits<word>::max();
        const auto n = slots_.size();
        check(n <= limit && code_.size() <= limit && workspace_ <= n &&
              group_first_.size() == dependencies_.size() && group_pc_.size() == dependencies_.size());
        std::vector<word> live(workspace_, limit);
        std::vector<mask> masks(n);
        std::size_t pc = 0, group = 0;
        auto next = [&] {
            check(pc < code_.size());
            return code_[pc++];
        };
        for (word i = 0; i < n; ++i) {
            if (group < group_first_.size() && group_first_[group] == i) {
                check(group_pc_[group] == pc);
                ++group;
            }
            check(group > 0 && slots_[i] < workspace_);
            masks[i] = dependencies_[group - 1];
            const auto op = next();
            check(op <= product);
            if (op == load) {
                const auto slot = next();
                check(slot < inputs_);
                if (dependencies)
                    check(slot < dependencies->size() && (*dependencies)[slot] == masks[i]);
            } else {
                const word arity = op >= sum ? next() : op >= plus ? 2 : op >= reciprocal ? 1 : 0;
                check(op < sum || arity > 2);
                mask required = 0;
                for (word j = 0; j < arity; ++j) {
                    const auto src = next();
                    check(src < i && live[slots_[src]] == src);
                    required |= masks[src];
                }
                check(masks[i] == required);
            }
            live[slots_[i]] = i;
        }
        check(pc == code_.size() && group == dependencies_.size());
        for (word src : outputs_)
            check(src < n && live[slots_[src]] == src);
    }
};

class tape_builder {
  public:
    using ref = std::uint32_t;

  private:
    using mask = std::uint64_t;
    using tape = numerical_tape;
    using opcode = tape::opcode;
    static constexpr ref invalid = std::numeric_limits<ref>::max();
    struct node {
        mask spins;
        opcode op;
        ref first; // input slot for load, otherwise offset into args_
        ref count;
        ref hash;
    };
    std::vector<node> nodes_;
    std::vector<ref> args_, buckets_;
    ref inputs_ = 0;

    // One flat index during construction. Compare actual ordered operands
    // on a hash match and keep the user's floating-point evaluation order.
    void grow() {
        const std::size_t n = buckets_.empty() ? 16 : 2 * buckets_.size();
        if (n <= buckets_.size())
            throw std::length_error("Numerical graph index too large");
        buckets_.assign(n, invalid);
        for (ref i = 0; i < nodes_.size(); ++i) {
            std::size_t slot = nodes_[i].hash & (n - 1);
            while (buckets_[slot] != invalid)
                slot = (slot + 1) & (n - 1);
            buckets_[slot] = i;
        }
    }
    void check(ref v) const {
        if (v >= nodes_.size())
            throw std::out_of_range("Invalid numerical graph operand");
    }
    ref intern(opcode op, const ref* v, std::size_t n, ref input = 0, mask spins = 0) {
        if (n > invalid)
            throw std::length_error("Too many numerical graph operands");
        ref hash = (input * 16777619U + ref(op)) ^ ref(n);
        for (std::size_t i = 0; i < n; ++i) {
            const ref arg = v[i];
            check(arg);
            spins |= nodes_[arg].spins;
            hash = (hash ^ arg) * 16777619U;
        }
        // Spread small consecutive inputs and power-of-two strides over the table.
        hash ^= hash >> 16;
        hash *= 0x9e3779b9U;
        hash ^= hash >> 16;
        if (nodes_.size() >= buckets_.size() - buckets_.size() / 4)
            grow();
        const auto last = buckets_.size() - 1;
        std::size_t slot = hash & last;
        while (buckets_[slot] != invalid) {
            const ref prev = buckets_[slot];
            const auto& found = nodes_[prev];
            if (found.hash == hash && found.op == op && found.count == n &&
                (op != tape::load || found.first == input) &&
                (!n || std::equal(v, v + n, args_.data() + found.first))) {
                if (found.spins != spins)
                    throw std::invalid_argument("A numerical input has inconsistent spin dependencies");
                return prev;
            }
            slot = (slot + 1) & last;
        }
        if (nodes_.size() >= invalid || n > invalid - args_.size())
            throw std::length_error("Numerical graph too large");
        const ref first = op == tape::load ? input : ref(args_.size());
        if (n)
            args_.insert(args_.end(), v, v + n);
        const auto id = ref(nodes_.size());
        nodes_.push_back({spins, op, first, ref(n), hash});
        buckets_[slot] = id;
        return id;
    }
    ref binary(opcode op, ref a, ref b) {
        const ref args[] = {a, b};
        return intern(op, args, 2);
    }
    ref fold(bool plus, const std::vector<ref>& args) {
        if (args.empty())
            return intern(plus ? tape::zero : tape::one, nullptr, 0);
        if (args.size() == 1) {
            check(args[0]);
            return args[0];
        }
        auto op = plus ? tape::plus : tape::times;
        if (args.size() > 2)
            op = plus ? tape::sum : tape::product;
        return intern(op, args.data(), args.size());
    }

  public:
    ref input(ref slot, mask spins = 0) {
        if (slot == invalid)
            throw std::length_error("Numerical input index too large");
        inputs_ = std::max(inputs_, slot + 1);
        return intern(tape::load, nullptr, 0, slot, spins);
    }
    ref add(const std::vector<ref>& args) { return fold(true, args); }
    ref multiply(const std::vector<ref>& args) { return fold(false, args); }
    ref add(ref a, ref b) { return binary(tape::plus, a, b); }
    ref multiply(ref a, ref b) { return binary(tape::times, a, b); }
    ref inverse(ref a) { return intern(tape::reciprocal, &a, 1); }
    ref conjugate(ref a) { return intern(tape::conj, &a, 1); }
    ref divide(ref a, ref b) { return binary(tape::ratio, a, b); }
    // Pull identical spin-dependent subproducts out of a sum without
    // distributing anything. Only terms still available enter a group.
    // Reusing the exact same node guarantees identical column assignments.
    ref factor_sum(const std::vector<ref>& terms) {
        using product = std::vector<ref>;
        auto group = [&](auto& self, std::vector<product>& rows, unsigned depth) -> ref {
            if (rows.size() == 1)
                return multiply(rows.front());
            std::map<ref, product> users;
            if (depth < 32) {
                for (ref i = 0; i < rows.size(); ++i) {
                    if (rows[i].size() < 2)
                        continue;
                    for (ref id : rows[i]) {
                        if (!nodes_[id].spins)
                            continue;
                        auto& v = users[id];
                        if (v.empty() || v.back() != i)
                            v.push_back(i);
                    }
                }
            }
            product order;
            for (auto& match : users)
                if (match.second.size() > 1)
                    order.push_back(match.first);
            std::stable_sort(order.begin(), order.end(),
                             [&](ref x, ref y) { return users.at(x).size() > users.at(y).size(); });
            product result;
            for (auto factor : order) {
                auto& indices = users.at(factor);
                auto live = [&](auto i) { return !rows[i].empty(); };
                if (std::count_if(indices.begin(), indices.end(), live) < 2)
                    continue;
                std::vector<product> residual;
                for (auto i : indices)
                    if (live(i)) {
                        auto& row = rows[i];
                        row.erase(std::find(row.begin(), row.end(), factor));
                        residual.emplace_back();
                        residual.back().swap(row);
                    }
                result.push_back(multiply(factor, self(self, residual, depth + 1)));
            }
            for (auto& row : rows)
                if (!row.empty())
                    result.push_back(multiply(row));
            return add(result);
        };
        std::vector<product> rows;
        rows.reserve(terms.size());
        for (auto i : terms) {
            const auto& n = nodes_.at(i);
            if (n.op == tape::product || n.op == tape::times)
                rows.emplace_back(args_.begin() + n.first, args_.begin() + n.first + n.count);
            else
                rows.push_back({i});
        }
        return group(group, rows, 0);
    }
    ref power(ref x, int exponent) {
        check(x);
        if (!exponent)
            return intern(tape::one, nullptr, 0);
        if (exponent < 0)
            x = inverse(x);
        unsigned n = exponent < 0 ? 0U - unsigned(exponent) : unsigned(exponent);
        ref result = invalid;
        for (;;) {
            if (n & 1U)
                result = result == invalid ? x : multiply(result, x);
            if (!(n >>= 1))
                return result;
            x = multiply(x, x);
        }
    }

    numerical_tape finish(const std::vector<ref>& roots) const {
        tape t;
        t.inputs_ = inputs_;
        if (roots.empty())
            return t;
        if (roots.size() > invalid)
            throw std::length_error("Too many numerical graph outputs");
        // A reverse walk through the topological order drops abandoned nodes,
        // including unused singular terms. Roots themselves must remain live.
        std::vector<ref> uses(nodes_.size());
        for (ref root : roots) {
            check(root);
            uses[root] = invalid;
        }
        std::vector<ref> order;
        std::size_t words = 0;
        for (std::size_t i = nodes_.size(); i-- > 0;) {
            if (!uses[i])
                continue;
            const auto& item = nodes_[i];
            order.push_back(ref(i));
            words += 1 + std::size_t(item.count) + (item.op == tape::load || item.count > 2);
            if (words > invalid)
                throw std::length_error("Numerical instruction stream too large");
            for (ref k = 0; k < item.count; ++k) {
                auto& count = uses[args_[item.first + k]];
                if (count != invalid)
                    ++count;
            }
        }
        // The mask at a parent is the union of the masks at its children.
        // Sorting stably by that mask preserves the topological order and
        // skips entire blocks in the inner spin loops.
        std::reverse(order.begin(), order.end());
        std::stable_sort(order.begin(), order.end(),
                         [&](ref a, ref b) { return nodes_[a].spins < nodes_[b].spins; });
        t.code_.reserve(words);
        t.slots_.reserve(order.size());
        t.outputs_.reserve(roots.size());
        std::vector<ref> destination(nodes_.size()), available;
        for (ref id : order) {
            const auto& item = nodes_[id];
            if (t.dependencies_.empty() || t.dependencies_.back() != item.spins) {
                t.dependencies_.push_back(item.spins);
                t.group_pc_.push_back(ref(t.code_.size()));
                t.group_first_.push_back(ref(t.slots_.size()));
            }
            t.code_.push_back(item.op);
            if (item.op == tape::load)
                t.code_.push_back(item.first);
            if (item.count > 2)
                t.code_.push_back(item.count);
            for (ref k = 0; k < item.count; ++k) {
                const ref src = args_[item.first + k];
                t.code_.push_back(destination[src]);
                if (uses[src] != invalid && !--uses[src])
                    available.push_back(t.slots_[destination[src]]);
            }
            destination[id] = ref(t.slots_.size());
            if (available.empty()) {
                t.slots_.push_back(t.workspace_++);
            } else {
                t.slots_.push_back(available.back());
                available.pop_back();
            }
        }
        for (ref root : roots)
            t.outputs_.push_back(destination[root]);
        return t;
    }
};
} // namespace hepcat::graph_detail
