#pragma once

#include "amplitude.hpp"
#include "one_loop.hpp"
#include "sewing_model.hpp"
#include "external_export.hpp"

#include <cstdio>

namespace hepcat {

inline constexpr char version[] = "0.1.0";

namespace detail {

// A single inline initializer prints the banner even when several source
// files include this header. Use stderr so programs can pipe their results.
inline const int startup_banner = std::fprintf(
    stderr,
    "HEPCAT %s\n"
    "High Energy Physics Constructive Amplitude Tool\n"
    "N. Christensen\n"
    "C++ guide: https://github.com/neilthec/hepcat/blob/factorization/csource/README.md\n"
    "Please cite HEPCAT if you use it in your research.\n"
    "We welcome contributions.\n",
    version);

} // namespace detail

} // namespace hepcat
