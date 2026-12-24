// Compile standalone with c++ -std=c++17 -O2 numerical_tape_tests.cpp
#include "numerical_tape.hpp"
#include "numerical_archive.hpp"

#include <iostream>

namespace {
using namespace hepcat::graph_detail;
using bits = std::uint64_t;
using ref = tape_builder::ref;

void require(bool ok, const char* what) {
    if (!ok)
        throw std::runtime_error(what);
}
template <class F> void rejects(F test) {
    try {
        test();
    } catch (const std::logic_error&) {
        return;
    }
    throw std::runtime_error("Invalid graph accepted");
}
template <class R> void near(std::complex<R> x, std::complex<R> y) {
    require(std::abs(x - y) <= 128 * std::numeric_limits<R>::epsilon() * std::max(R(1), std::abs(y)),
            "Numerical graph disagrees with direct arithmetic");
}

// Both the first and last spin bit are used. The middle input is invariant
// for any change of spins at the same point.
constexpr bits high = bits(1) << 63;
numerical_tape example() {
    tape_builder b;
    auto x = b.input(0, high), y = b.input(1), z = b.input(2, 1), w = b.input(4, 1 | high);
    auto n = b.add({x, y, z, x}), d = b.multiply({z, y, z});
    auto root = b.divide(n, d);
    auto other = b.add({w, b.conjugate(root), b.power(x, -3), b.power(z, 5)});
    auto t = b.finish({root, other, n, d, root});
    t.validate();
    require(t.input_count() == 5 && t.output_count() == 5, "Sparse or repeated slot");
    require(t.workspace_size() < t.cache_size() && t.bytes() > sizeof(t), "No workspace reuse");
    require(x == b.input(0, high) && n == b.add({x, y, z, x}) && root == b.divide(n, d) &&
                b.multiply(y, z) == b.multiply({y, z}),
            "Identical inputs or operations not shared");
    require(n != b.add({x, x, y, z}), "Floating-point addition reordered");
    rejects([&] { b.input(0, 1); });
    rejects([&] { b.add(x, ~ref(0)); });
    rejects([&] { b.finish({~ref(0)}); });
    return t;
}
template <class C> std::vector<C> direct(const C* v) {
    const auto x = v[0], y = v[1], z = v[2], w = v[4];
    const auto n = x + y + z + x, d = z * y * z;
    return {n / d, w + std::conj(n / d) + C(1) / (x * x * x) + z * z * z * z * z, n, d, n / d};
}
template <class R> void evaluate(const numerical_tape& t) {
    using C = std::complex<R>;
    std::vector<C> one(t.workspace_size()), output(t.output_count()), cache(t.cache_size());
    for (std::size_t n : {1, 2, 3, 4, 7, 8, 17}) {
        std::vector<C> in(n * t.input_count()), scratch(n * t.workspace_size()), out(n * t.output_count());
        for (std::size_t i = 0; i < in.size(); ++i)
            in[i] = C(R(i + 2) / R(n + 1), R(i % 11) / R(7));
        t.evaluate_batch(in.data(), n, scratch.data(), out.data());
        std::vector<C> bank(n * t.cache_size()), got(n * t.output_count()), dirty(in.size());
        t.evaluate_cached_batch(in.data(), n, bank.data(), got.data());
        for (std::size_t i = 0; i < out.size(); ++i)
            near(got[i], out[i]);
        for (bits change : {bits(0), high, bits(1), high | 1, bits(2)}) {
            std::fill(dirty.begin(), dirty.end(), C(std::numeric_limits<R>::quiet_NaN()));
            for (std::size_t k = 0; k < n; ++k) {
                if (change & high)
                    dirty[k] = (in[k] = -in[k]);
                if (change & 1)
                    dirty[2 * n + k] = (in[2 * n + k] += C(R(.125), R(.25)));
                if (change & (high | 1))
                    dirty[4 * n + k] = (in[4 * n + k] *= C(0, 1));
            }
            t.evaluate_cached_batch(dirty.data(), n, bank.data(), got.data(), change, false);
            t.evaluate_batch(in.data(), n, scratch.data(), out.data());
            for (std::size_t i = 0; i < out.size(); ++i)
                near(got[i], out[i]);
        }
        for (std::size_t k = 0; k < n; ++k) {
            C v[5];
            for (std::size_t j = 0; j < 5; ++j)
                v[j] = in[n * j + k];
            auto expected = direct(v);
            t.evaluate(v, one.data(), output.data());
            for (std::size_t j = 0; j < output.size(); ++j) {
                near(out[n * j + k], expected[j]);
                near(output[j], expected[j]);
            }
            t.evaluate_cached(v, cache.data(), output.data());
            for (std::size_t j = 0; j < output.size(); ++j)
                near(output[j], expected[j]);
            for (bits change : {bits(0), high, bits(1), high | 1, bits(1), bits(2)}) {
                if (change & 1)
                    v[2] += C(R(.125), R(.25));
                if (change & high)
                    v[0] = -v[0];
                if (change & (high | 1))
                    v[4] *= C(0, 1);
                expected = direct(v);
                C dirty[5];
                // Untouched slots must come from cache, even with stale input data.
                std::fill_n(dirty, 5, C(std::numeric_limits<R>::quiet_NaN()));
                if (change & high)
                    dirty[0] = v[0];
                if (change & 1)
                    dirty[2] = v[2];
                if (change & (high | 1))
                    dirty[4] = v[4];
                t.evaluate_cached(dirty, cache.data(), output.data(), change);
                for (std::size_t j = 0; j < output.size(); ++j)
                    near(output[j], expected[j]);
            }
        }
    }
    t.evaluate_batch<C>(nullptr, 0, nullptr, nullptr);
    rejects([&] { t.evaluate_batch<C>(nullptr, ~std::size_t(0), nullptr, nullptr); });
    t.evaluate_cached_batch<C>(nullptr, 0, nullptr, nullptr);
    rejects([&] { t.evaluate_cached_batch<C>(nullptr, ~std::size_t(0), nullptr, nullptr); });
}

// Exercise all 16,384 assignments of fourteen binary spin columns. The
// longest chain depends on bit 0, so the least expensive order is reversed.
void spin_walk() {
    constexpr unsigned n = 14;
    tape_builder b;
    std::vector<ref> terms;
    for (unsigned j = 0; j < n; ++j) {
        auto x = b.input(j, bits(1) << j), acc = x;
        for (unsigned i = j + 1; i < n; ++i)
            acc = b.add(acc, x);
        terms.push_back(acc);
    }
    auto t = b.finish({b.add(terms)});
    auto order = t.spin_order(n);
    require(order.size() == n && t.spin_order(0).empty(), "Missing spin bits");
    for (unsigned j = 0; j < n; ++j)
        require(order[j] == (bits(1) << (n - 1 - j)), "Wrong spin update order");
    auto full = t.spin_order(64);
    require(full.size() == 64 && full[0] == (bits(1) << n) && full[63 - n] == high,
            "Stable tie order at bit 63");
    rejects([&] { t.spin_order(65); });
    using C = std::complex<double>;
    std::vector<C> cache(t.cache_size());
    C in[n], value;
    for (unsigned j = 0; j < n; ++j)
        in[j] = C(1, j);
    t.evaluate_cached(in, cache.data(), &value);
    unsigned state = 0;
    std::vector<bool> seen(1u << n);
    for (unsigned i = 0; i < (1u << n); ++i) {
        if (i) {
            unsigned flip = 0;
            while (!(i & (1u << flip)))
                ++flip;
            state ^= unsigned(order[flip]);
            in[n - 1 - flip] = -in[n - 1 - flip];
            t.evaluate_cached(in, cache.data(), &value, order[flip]);
        }
        require(!seen[state], "Repeated spin assignment");
        seen[state] = true;
        C expected = 0;
        for (unsigned j = 0; j < n; ++j)
            expected += double(n - j) * in[j];
        near(value, expected);
    }
}

void boundaries() {
    using C = std::complex<double>;
    tape_builder b;
    auto empty = b.finish({});
    empty.validate();
    empty.evaluate<C>(nullptr, nullptr, nullptr);
    auto zero = b.add({}), one = b.multiply({});
    b.inverse(zero); // unreachable singular term
    auto t = b.finish({zero, one, b.power(zero, 0)});
    t.validate();
    require(!t.input_count() && t.operation_count() == 2, "Unexpected live instructions");
    C scratch[3], out[3];
    t.evaluate<C>(nullptr, scratch, out);
    require(out[0] == C(0) && out[1] == C(1) && out[2] == C(1), "Bad identity elements");
    auto x = b.input(0);
    auto p = b.finish({b.power(x, INT_MIN)});
    p.validate();
    C i(0, 1);
    require(p.workspace_size() == 1, "Power chain needs just one register");
    p.evaluate(&i, scratch, out);
    near(out[0], C(1));

    // A deep graph must not use recursive evaluation or scheduling. Each
    // addition overwrites its source when its last use is reached.
    auto acc = x;
    for (int j = 0; j < 100000; ++j)
        acc = b.add(acc, x);
    auto chain = b.finish({acc});
    chain.validate();
    require(chain.operation_count() == 100001 && chain.workspace_size() == 2, "Deep chain layout");
    chain.evaluate(&i, scratch, out);
    near(out[0], C(0, 100001));
}

enum class mode : std::uint8_t { plain, crossed };
struct parameters {
    mode type{};
    bool on{};
    std::string name;
    std::vector<std::vector<int>> orders;
    long double factor{};
    double divisor{};
    numerical_tape tape;
    template <class A> void archive(A& a) { a(type, on, name, orders, factor, divisor, tape); }
    void validate() const {
        if (type > mode::crossed || !divisor)
            throw std::invalid_argument("Invalid parameters");
        tape.validate();
    }
};

void archives(const numerical_tape& t) {
    parameters p{
        mode::crossed, true, std::string("a\0b", 3), {{1, -2}, {}, {INT_MIN, 3}}, std::nextafter(1.L, 2.L),
        1.25,          t};
    auto bytes = pack(p);
    auto copy = unpack<parameters>(bytes);
    require(copy.type == p.type && copy.on == p.on && copy.name == p.name && copy.orders == p.orders &&
                copy.factor == p.factor && copy.divisor == p.divisor && pack(copy) == bytes,
            "Graph archive round trip failed");
    evaluate<long double>(copy.tape);
    rejects([&] { unpack<parameters>(bytes + "x"); });
    rejects([&] { unpack<parameters>(bytes.substr(0, 4)); });
    rejects([&] { unpack<parameters>(bytes.substr(0, bytes.size() - 1)); });
    bytes.back() ^= 1;
    rejects([&] { unpack<parameters>(bytes); });
    p.divisor = 0;
    rejects([&] { unpack<parameters>(pack(p)); }); // valid checksum, invalid root
    // Exercise the count guard with a valid checksum on a malformed vector.
    rejects([&] { unpack<numerical_tape>(pack(std::vector<bits>{~bits(0)})); });
}
} // namespace

int main() {
    auto tape = example();
    evaluate<double>(tape);
    spin_walk();
    boundaries();
    archives(tape);
    std::cout << "Numerical graph tape and archive checks passed\n";
}
