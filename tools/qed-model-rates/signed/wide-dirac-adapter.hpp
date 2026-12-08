#pragma once
#include "validation_precision.hpp"
#include <vector>
namespace wide_dirac {
namespace prec = hepcat::validation::precision;
using real = mpf_class;
struct complex {
    prec::number v;
    complex() = default;
    complex(int a) : v(real(a)) {}
    complex(const real &a) : v(a) {}
    complex(int a, int b) : v(real(a), real(b)) {}
    complex(const prec::number &a) : v(a) {}
    complex operator+(const complex &b) const { return v + b.v; }
    complex operator-(const complex &b) const { return v - b.v; }
    complex operator-() const { return -v; }
    complex operator*(const complex &b) const { return v * b.v; }
    complex operator/(const complex &b) const { return v * b.v.reciprocal(); }
    complex &operator+=(const complex &b) {
        v += b.v;
        return *this;
    }
    complex &operator-=(const complex &b) {
        v = v - b.v;
        return *this;
    }
    complex &operator/=(const complex &b) {
        v = v * b.v.reciprocal();
        return *this;
    }
};
inline complex operator*(const real &l, const complex &r) { return prec::number(l) * r.v; }
using spinor = std::array<complex, 2>;
struct point {
    const prec::phase_point &original;
    const std::vector<prec::four> &momenta;
    const std::vector<real> &masses;
    const std::vector<real> &scalar_products;
    std::vector<spinor> angles, squares;
    explicit point(const prec::phase_point &p)
        : original(p), momenta(p.momenta), masses(p.masses), scalar_products(p.scalar_products) {
        for (auto &z : p.angles)
            angles.push_back({z[0], z[1]});
        for (auto &z : p.squares)
            squares.push_back({z[0], z[1]});
    }
    spinor reference(int i, bool angle) const {
        auto z = original.reference(i, angle);
        return {z[0], z[1]};
    }
};
inline real power_int(real e, int n) {
    real out;
    mpf_pow_ui(out.get_mpf_t(), e.get_mpf_t(), n);
    return out;
}
} // namespace wide_dirac
