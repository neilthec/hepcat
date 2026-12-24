// Binary128 math for a private rebuild of the generated SPINAS process using
// GNU C++23 and libquadmath. Retain the installed headers and source algebra.
#pragma once

#include <cmath>
#include <complex>
#include <iostream>
#include <limits>
#include <quadmath.h>
#include <string>
#include <type_traits>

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
// Integer momentum labels must stay integral when the private copy replaces
// std::abs by hepcat_quad::abs.
template<class T, std::enable_if_t<std::is_integral_v<T>, int> = 0>
inline auto abs(T x) { return std::abs(x); }
inline real abs(real x) { return fabsq(x); }
inline real sqrt(real x) { return sqrtq(x); }
inline real sin(real x) { return sinq(x); }
inline real cos(real x) { return cosq(x); }
inline real tan(real x) { return tanq(x); }
inline real exp(real x) { return expq(x); }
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
inline complex from_quad_complex(__complex128 z) { return {crealq(z),cimagq(z)}; }
inline complex sin(const complex& z) { return from_quad_complex(csinq(quad_complex(z))); }
inline complex cos(const complex& z) { return from_quad_complex(ccosq(quad_complex(z))); }
inline complex tan(const complex& z) { return from_quad_complex(ctanq(quad_complex(z))); }
inline complex exp(const complex& z) { return from_quad_complex(cexpq(quad_complex(z))); }
inline complex log(const complex& z) { return from_quad_complex(clogq(quad_complex(z))); }
inline complex pow(const complex& x, const complex& y) {
    return from_quad_complex(cpowq(quad_complex(x),quad_complex(y)));
}
inline complex pow(const complex& x, real y) { return pow(x,complex{y,0}); }
inline complex sqrt(const complex& z) { return from_quad_complex(csqrtq(quad_complex(z))); }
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
