#pragma once
#include <array>

namespace hepcat::sm_loop {
// Spin and color sums divided by incident multiplicities, before phase
// space and identical-particle factors. Virtual entries include 2 Re B*V.
struct host_virtual {
    long double born=0, ew_finite=0, ew_single=0, ew_double=0,
        qcd_finite=0, qcd_single=0, qcd_double=0;
    // Born with T_i.T_j inserted, all outgoing charges, 12 13 14 23 24 34.
    std::array<long double,6> color{};
    // The separately finite EW correction can use its own Born input.
    long double ew_born=0;
};
}
