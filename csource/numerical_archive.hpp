// Standalone SPINAS graph data. Serialize fields, never C++ structs, addresses
// or padding. The version identifies the record layout. The checksum detects
// accidental corruption, not tampering.
#pragma once

#include <climits>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <iomanip>
#include <limits>
#include <locale>
#include <sstream>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

namespace hepcat::graph_detail {
namespace archive_detail {
using byte_count = std::uint64_t;
inline constexpr char magic[] = "HEPCAT-graph-1";
static_assert(CHAR_BIT == 8 && sizeof(int) == 4 && INT_MIN == -2147483647 - 1);

inline void require(bool ok) {
    if (!ok)
        throw std::invalid_argument("Invalid or incompatible HEPCAT graph archive");
}
inline void check_endian() {
    const std::uint32_t x = 1;
    require(*reinterpret_cast<const unsigned char*>(&x) == 1);
}
inline byte_count checksum(const char* p, std::size_t n) {
    byte_count h = 14695981039346656037ULL;
    for (std::size_t i = 0; i < n; ++i)
        h = (h ^ static_cast<unsigned char>(p[i])) * 1099511628211ULL;
    return h;
}
template <class T> struct is_vector : std::false_type {};
template <class T, class A> struct is_vector<std::vector<T, A>> : std::true_type {};
template <class T> constexpr bool bulk = std::is_integral_v<T> && !std::is_same_v<T, bool>;

struct writer {
    std::string bytes;
    template <class T> void integer(T x) { bytes.append(reinterpret_cast<const char*>(&x), sizeof(T)); }
    template <class T> void field(const T& x) {
        if constexpr (std::is_same_v<T, bool>) {
            integer(std::uint8_t(x));
        } else if constexpr (std::is_integral_v<T>) {
            integer(x);
        } else if constexpr (std::is_enum_v<T>) {
            integer(static_cast<std::underlying_type_t<T>>(x));
        } else if constexpr (std::is_floating_point_v<T>) {
            // A Mac and a cluster node can have different long double ABIs.
            // There are only a few floating literals relative to tape words.
            require(std::isfinite(x));
            std::ostringstream out;
            out.imbue(std::locale::classic());
            out << std::scientific << std::setprecision(std::numeric_limits<T>::max_digits10) << x;
            const auto s = out.str();
            require(out.good() && s.size() <= 64);
            integer(std::uint8_t(s.size()));
            bytes += s;
        } else if constexpr (std::is_same_v<T, std::string>) {
            integer(byte_count(x.size()));
            bytes += x;
        } else if constexpr (is_vector<T>::value) {
            using E = typename T::value_type;
            integer(byte_count(x.size()));
            if constexpr (bulk<E>) {
                if (!x.empty())
                    bytes.append(reinterpret_cast<const char*>(x.data()), x.size() * sizeof(E));
            } else {
                for (const E& elem : x)
                    field(elem);
            }
        } else {
            // The same archive member describes input and output. The writer
            // only observes const references to avoid copying an entire graph.
            const_cast<T&>(x).archive(*this);
        }
    }
    template <class... T> void operator()(const T&... values) { (field(values), ...); }
};

class reader {
    const char* p;
    std::size_t left, budget;

    const char* take(std::size_t n) {
        require(n <= left);
        const char* start = p;
        p += n;
        left -= n;
        return start;
    }
    template <class T> T integer() {
        T x;
        std::memcpy(&x, take(sizeof(T)), sizeof(T));
        return x;
    }
    // Check encoded lengths before allocation. Allow for alignment and the
    // extra space in a vector of records containing empty nested vectors.
    template <class V> std::size_t count(const V& v) {
        using E = typename V::value_type;
        const auto n = integer<byte_count>();
        require(n <= v.max_size() && n <= budget / sizeof(E) && n <= left / (bulk<E> ? sizeof(E) : 1));
        budget -= n * sizeof(E);
        return static_cast<std::size_t>(n);
    }
    template <class T> void field(T& x) {
        if constexpr (std::is_same_v<T, bool>) {
            auto b = integer<std::uint8_t>();
            require(b <= 1);
            x = (b != 0);
        } else if constexpr (std::is_integral_v<T>) {
            x = integer<T>();
        } else if constexpr (std::is_enum_v<T>) {
            x = static_cast<T>(integer<std::underlying_type_t<T>>());
        } else if constexpr (std::is_floating_point_v<T>) {
            const auto n = integer<std::uint8_t>();
            require(n && n <= 64);
            std::istringstream in(std::string(take(n), n));
            in.imbue(std::locale::classic());
            in >> x;
            require(!in.fail() && in.eof() && std::isfinite(x));
        } else if constexpr (std::is_same_v<T, std::string>) {
            const auto n = count(x);
            x.assign(take(n), n);
        } else if constexpr (is_vector<T>::value) {
            using E = typename T::value_type;
            const auto n = count(x);
            x.resize(n);
            if constexpr (bulk<E>) {
                if (n)
                    std::memcpy(x.data(), take(n * sizeof(E)), n * sizeof(E));
            } else if constexpr (std::is_same_v<E, bool>) {
                for (std::size_t i = 0; i < n; ++i) {
                    bool b;
                    field(b);
                    x[i] = b;
                }
            } else {
                for (auto& elem : x)
                    field(elem);
            }
        } else {
            x.archive(*this);
        }
    }

  public:
    explicit reader(const std::string& bytes) : p(bytes.data()), left(bytes.size()) {
        check_endian();
        require(std::memcmp(take(sizeof(magic)), magic, sizeof(magic)) == 0);
        const auto expected = integer<byte_count>();
        require(expected == checksum(p, left));
        const auto max = std::numeric_limits<std::size_t>::max();
        budget = left <= max / 32 ? left * 32 : max;
    }
    template <class... T> void operator()(T&... values) { (field(values), ...); }
    void done() const { require(left == 0); }
};
} // namespace archive_detail

template <class T> std::string pack(const T& record) {
    using namespace archive_detail;
    check_endian();
    writer w;
    w.bytes.append(magic, sizeof(magic));
    w.integer(byte_count(0));
    const auto start = w.bytes.size();
    w(record);
    const auto hash = checksum(w.bytes.data() + start, w.bytes.size() - start);
    std::memcpy(w.bytes.data() + sizeof(magic), &hash, sizeof(hash));
    return std::move(w.bytes);
}

template <class T> T unpack(const std::string& bytes) {
    archive_detail::reader r(bytes);
    T record{};
    r(record);
    r.done();
    record.validate();
    return record;
}
} // namespace hepcat::graph_detail
