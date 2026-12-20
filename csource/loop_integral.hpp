#pragma once
#include <array>
#include <complex>
#include <functional>
#include <map>
#include <vector>
#include <utility>

namespace hepcat::loop_sewing::integral {
using real = long double;
using complex = std::complex<real>;
// Gauss-Legendre nodes and weights on the unit interval.
std::vector<std::pair<real,real>> unit_rule(unsigned order);
// Entries of a two-component momentum or polarization dyad, row-major.
using dyad = std::array<complex,4>;
dyad momentum(complex energy,complex px,complex py,complex pz);
complex inner(const dyad&,const dyad&);

// Polynomial in the four entries of the loop momentum dyad, t and epsilon.
// t^2 is minus the square of the orthogonal loop momentum. For integrals
// without IR singularities we only need first order in epsilon.
using powers = std::array<unsigned,6>;
struct polynomial {
    std::map<powers,complex> terms;
    polynomial() = default;
    polynomial(complex);
    polynomial(real x) : polynomial(complex(x)) {}
    static polynomial variable(unsigned i);
    polynomial& operator+=(const polynomial&);
    polynomial& operator-=(const polynomial&);
    polynomial& operator*=(complex);
};
polynomial operator+(polynomial,const polynomial&);
polynomial operator-(polynomial,const polynomial&);
polynomial operator-(polynomial);
polynomial operator*(const polynomial&,const polynomial&);
polynomial operator*(real,polynomial);
polynomial operator*(complex,polynomial);

struct link {
    dyad shift;
    real mass; // denominator (ell + shift)^2 - mass^2 + i0
};
struct result {
    complex uv{},finite{}; // coefficient of Delta_UV, then finite part
    result& operator+=(const result&);
};
struct settings {
    real scale = 1;
    unsigned order = 16;
    real deformation = 0; // positive on a timelike cut
    std::size_t max_samples = 2000000;
};

// Integral normalized by i*pi^(D/2), with the usual Delta_UV convention.
// sample() includes the unit-cube Jacobian. A quadrature estimate must be
// checked under refinement. Endpoint IR singularities need a separate route.
class moment_integral {
  public:
    moment_integral(const std::vector<link>&,const polynomial&,settings);
    // Equal-mass scalar integrals specified by the neighboring invariants
    // (then diagonals for the box), without a choice of momentum frame.
    static moment_integral scalar(const std::vector<real>& invariants,real mass2,settings);
    std::size_t dimension() const { return lines.size()-1; }
    result sample(const std::vector<real>&) const;
    result evaluate() const;
  private:
    moment_integral(const std::vector<link>&,const polynomial&,settings,const std::vector<real>&);
    struct radial {
        powers exponent;
        int power;
        complex uv,regular;
    };
    std::vector<radial> moments;
    std::vector<link> lines;
    std::vector<real> distance;
    settings opt;
    real normalization{};
    bool constant{};
    result at(const std::vector<real>&) const;
};
} // namespace hepcat::loop_sewing::integral
