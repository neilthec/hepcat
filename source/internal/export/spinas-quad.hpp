// Binary128 math for a private rebuild of the generated SPINAS process using
// GNU C++23 and libquadmath. Retain the installed headers and source algebra.
#pragma once

#include <cmath>
#include <complex>
#include <iostream>
#include <limits>
#include <quadmath.h>
#include <string>

namespace hepcat_quad {
using real = __float128;
using complex = std::complex<real>;
// Older libstdc++ releases do not specialize numeric_limits for __float128.
// Use libquadmath's constants wherever the private SPINAS copy queries ldouble.
struct real_limits {
    static constexpr int digits = FLT128_MANT_DIG;
    static constexpr real epsilon() { return FLT128_EPSILON; }
    static constexpr real min() { return FLT128_MIN; }
    static constexpr real max() { return FLT128_MAX; }
    static constexpr real infinity() { return __builtin_huge_valq(); }
};
static_assert(real_limits::digits == 113 && sizeof(real) == 16);
using std::to_string;
inline bool isfinite(real x) { return finiteq(x) != 0; }
inline bool isnormal(real x) { return finiteq(x) && fabsq(x) >= real_limits::min(); }
inline real abs(real x) { return fabsq(x); }
inline real sqrt(real x) { return sqrtq(x); }
inline real sin(real x) { return sinq(x); }
inline real cos(real x) { return cosq(x); }
inline real acos(real x) { return acosq(x); }
inline real atan2(real y, real x) { return atan2q(y,x); }
inline real hypot(real x, real y) { return hypotq(x,y); }
inline real copysign(real x, real y) { return copysignq(x,y); }
inline real floor(real x) { return floorq(x); }
inline real fma(real x, real y, real z) { return fmaq(x,y,z); }
inline real ldexp(real x, int exponent) { return ldexpq(x,exponent); }
inline real frexp(real x, int* exponent) { return frexpq(x,exponent); }
inline real abs(const complex& z) { return hypotq(z.real(),z.imag()); }
inline real arg(const complex& z) { return atan2q(z.imag(),z.real()); }
inline complex polar(const real& radius, const real& angle) { return {radius*cosq(angle),radius*sinq(angle)}; }
inline real log(real x) { return logq(x); }
inline real pow(real x, real y) { return powq(x,y); }
inline __complex128 quad_complex(const complex& z) {
    __complex128 x;
    __real__ x = z.real();
    __imag__ x = z.imag();
    return x;
}
inline complex log(const complex& z) {
    const auto value = clogq(quad_complex(z));
    return {crealq(value),cimagq(value)};
}
inline complex pow(const complex& x, const complex& y) {
    const auto value = cpowq(quad_complex(x),quad_complex(y));
    return {crealq(value),cimagq(value)};
}
inline complex pow(const complex& x, real y) { return pow(x,complex{y,0}); }
inline complex sqrt(const complex& z) {
    const auto result = csqrtq(quad_complex(z));
    return {crealq(result),cimagq(result)};
}
inline std::string to_string(real x) {
    char buffer[128];
    quadmath_snprintf(buffer,sizeof(buffer),"%.36Qg",x);
    return buffer;
}
inline std::ostream& operator<<(std::ostream& out,real x) { return out << to_string(x); }
inline std::ostream& operator<<(std::ostream& out,const complex& z) {
    return out << '(' << to_string(z.real()) << ',' << to_string(z.imag()) << ')';
}
}
namespace spinas { using hepcat_quad::operator<<; }
